"""Audit Quarter 4 of Kepler-359 d. Run from repository root with .venv/bin/python."""

import os

for variable in (
    "NUMBA_NUM_THREADS",
    "OMP_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[variable] = "1"
os.environ["EXOMOONS_RUN"] = "kepler2_rerun"

import concurrent.futures
import json
from pathlib import Path
import sys
import warnings

import numpy as np
from astropy.io import fits
from exomoons import depthfit, gauntlet2, search, vet
from exomoons.config import BKJD0, BTJD0
from exomoons.lc import KEPLER_BITMASK
from pandoramoon.search import cadence_times, model_flux

sys.path.insert(0, str(Path.cwd() / "scripts"))
from kepler_depth_replay import marginal_groups

PID = "KOI-2092.03"
HERE = Path(__file__).resolve().parent


def prep():
    context = vet._context(PID)
    lcd, keep = context["lcd"], context["keep"]
    cad, quarter = lcd.cadence_s[keep], lcd.sector[keep]
    use_wide_priors = vet.PLANET_EDGE in " | ".join(
        context["extra"].get("det_warnings", [])
    )
    _, lc, priors, _, _ = gauntlet2.window_likelihood(context, wide=use_wide_priors)
    taus = depthfit.group_taus(lcd, keep)
    return context, lc, cad, quarter, priors, taus, use_wide_priors


def window_groups(like, best, quarter, epoch, fixed=False):
    model = depthfit._model_flux0 if fixed else model_flux
    planet, moon = (model(like, best[k]) for k in ("planet", "moon"))
    points = 0.5 * like.inv_var * ((like.data - planet) ** 2 - (like.data - moon) ** 2)
    return [
        dict(
            quarter=int(q),
            epoch=int(e),
            n_fit=int(count),
            delta_chi2=float(2 * points[(quarter == q) & (epoch == e)].sum()),
        )
        for (q, e), count in zip(
            *np.unique(np.stack((quarter, epoch), axis=1), axis=0, return_counts=True)
        )
    ]


def sample(key):
    context, lc, cad, quarter, priors, taus, wide = prep()
    g = context["g"]
    q_fit = quarter[lc["in_window"]]
    mask = q_fit != 4 if key == "omit_q4" else np.ones(q_fit.size, dtype=bool)
    like = search.planet_likelihood(lc, cad, quarter, g["P"], sel=mask, depth_tau=taus)
    det = search.detect_screen(like, priors)
    time = cadence_times(like)
    epoch = np.rint((time - g["T0"]) / g["P"]).astype(int)
    q_fit = q_fit[mask]
    factors = {
        label: dict(
            zip(
                like.depth["labels"],
                depthfit.depth_factors(like, depthfit._model_flux0(like, params))[0],
            )
        )
        for label, params in det["best"].items()
    }
    out = dict(
        test=key,
        wide_priors=wide,
        n_fit=int(mask.sum()),
        quarter_numbers=np.unique(q_fit).tolist(),
        dlnz=det["dlnz"],
        dlnz_err=det["dlnz_err"],
        dlnz_runs=det.get("dlnz_runs"),
        candidate=det["candidate"],
        jackknife=det["jackknife"],
        best=det["best"],
        factors=factors,
        notes=det["warnings"],
        per_epoch=window_groups(like, det["best"], q_fit, epoch),
    )
    if key == "all_quarters":
        best = context["extra"]["det_best"]
        out["first_fit_by_epoch"] = window_groups(like, best, q_fit, epoch, fixed=True)
        for fit, params in [("first_fit", best), ("depth_fit", det["best"])]:
            out[fit + "_marginal_by_quarter"] = dict(
                zip(
                    like.depth["labels"],
                    marginal_groups(like, params["moon"])
                    - marginal_groups(like, params["planet"]),
                )
            )
    path = HERE / f"quarter_{key}.json"
    path.write_text(json.dumps(search._jsonable(out), indent=2))
    print(key, out["dlnz"], out["candidate"], flush=True)
    return path.name


def measure_coverage():
    context, lc, cad, quarter, priors, taus, wide = prep()
    g, lcd, keep = context["g"], context["lcd"], context["keep"]
    epoch = np.rint((lc["time_all"] - g["T0"]) / g["P"]).astype(int)
    from_centre = lc["time_all"] - (g["T0"] + epoch * g["P"])
    out = {}
    for q in sorted(set(quarter)):
        e = epoch[quarter == q]
        sec = quarter == q
        k = sec & (np.abs(from_centre) < g["T14"] / 2)
        out[str(q)] = dict(
            fit_epochs=sorted(set(e[lc["in_window"][sec]])),
            in_transit_cadences={
                str(ep): int((k & (epoch == ep)).sum()) for ep in sorted(set(epoch[k]))
            },
            crowd=float(lcd.meta.get("crowdsap", {}).get(q, np.nan)),
        )
    for transient in context["trans"].to_dict(orient="records"):
        e = int(transient["epoch"])
        for q, record in out.items():
            if str(e) in record["in_transit_cadences"]:
                fields = dict(
                    delta_ppm=float(transient["delta"] * 1e6),
                    err_ppm=float(transient["delta_err"] * 1e6),
                    good=bool(transient["good"]),
                    epoch=e,
                )
                record.setdefault("epoch_depth", []).append(fields)
    fpath = Path("data/raw_kepler/006696580/kplr006696580-2010078095331_llc.fits")
    with fits.open(fpath) as f:
        h0, h1 = [f[i].header for i in (0, 1)]
        out["q4_headers"] = {
            k: (h0[k] if k in h0 else h1.get(k))
            for k in (
                "QUARTER",
                "SEASON",
                "MODULE",
                "OUTPUT",
                "CHANNEL",
                "CROWDSAP",
                "FLFRCSAP",
            )
        }
        raw = f[1].data
        times = np.asarray(raw["TIME"], float) + (BKJD0 - BTJD0)
        quality = raw["SAP_QUALITY"].astype(int)
        out["q4_quality"] = {}
        marginal = np.zeros(keep.shape, dtype=bool)
        for e in (-8, -7):
            tc = g["T0"] + e * g["P"]
            hit = np.abs(times - tc) < g["T14"] / 2
            flags = quality[hit]
            out["q4_quality"][str(e)] = dict(
                flags=flags.tolist(),
                default_masked=int(np.count_nonzero(flags & KEPLER_BITMASK)),
            )
            for time in times[hit & ((quality & 128) != 0)]:
                marginal |= (lcd.sector == 4) & np.isclose(
                    lcd.time, time, rtol=0, atol=1e-8
                )
    alternatives = vet.epoch_depths(dict(context, keep=keep & ~marginal))
    out["q4_without_cosmic_ray_flags"] = alternatives[alternatives.sector == 4].to_dict(
        "records"
    )
    out["planet_comparison"] = {}
    for pid in ("KOI-2092.01", "KOI-2092.02", PID):
        cmp_context = context if pid == PID else vet._context(pid)
        cmp = vet.epoch_depths(cmp_context)
        groups = [
            ("Q4", cmp.sector == 4),
            ("later", cmp.sector != 4),
            ("same_channel_later", cmp.sector.isin([8, 12, 16])),
        ]
        out["planet_comparison"][cmp_context["p"].pl_name] = {}
        for name, mask in groups:
            sub = cmp[mask]
            weights = 1 / sub.depth_err**2
            out["planet_comparison"][cmp_context["p"].pl_name][name] = dict(
                count=len(sub),
                mean_ppm=float(1e6 * np.average(sub.depth, weights=weights)),
                err_ppm=float(1e6 / np.sqrt(weights.sum())),
            )
    (HERE / "quarter_coverage.json").write_text(
        json.dumps(search._jsonable(out), indent=2)
    )
    depths = vet.epoch_depths(context)
    depths = depths.assign(
        depth_ppm=depths.depth * 1e6, error_ppm=depths.depth_err * 1e6
    )
    depths[["epoch", "sector", "depth_ppm", "error_ppm"]].to_json(
        HERE / "fixed_shape_depths.json", orient="records", indent=2
    )


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    if len(sys.argv) > 1 and sys.argv[1] == "coverage":
        measure_coverage()
    else:
        with concurrent.futures.ProcessPoolExecutor(2) as pool:
            list(pool.map(sample, ("all_quarters", "omit_q4")))
