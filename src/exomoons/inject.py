"""Injection-recovery: add synthetic moons to real light curves and rerun the full search on them.

The injected signal is the ratio of Pandora's planet+moon flux to its planet-only flux, using the
planet's fitted parameters, multiplied into the cleaned (not yet detrended) light curve. The real
planet transit and the real noise stay; the moon's dips and the planet's barycentric wobble are added.
The whole pipeline (ephemeris fit, detrending, timing, stacking, Pandora detect) then runs unchanged.
"""
import json
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from . import search
from .config import RESULTS
from .physics import G, M_EARTH, M_SUN, R_EARTH, R_SUN, mass_from_radius, semi_major_axis

RADII = (1.0, 2.0, 3.0, 4.0, 6.0)   # moon radius [R_earth]
FRACS = (0.1, 0.25, 0.45)           # moon semi-major axis [Hill radii]; prograde stability ends at ~0.49


def hill_radius(g, ms, mp_kg):
    """Hill radius [m] with the semi-major axis from Kepler's law (robust to eccentric orbits)."""
    return semi_major_axis(g["P"], ms) * (mp_kg / (3 * ms * M_SUN)) ** (1 / 3)


def moon_factor(g, rs, ms, mp_kg, r_moon_re, a_frac, rng):
    import pandoramoon as pandora
    R_star = rs * R_SUN
    R_H = hill_radius(g, ms, mp_kg)
    a_m = a_frac * R_H
    M_m = min(float(mass_from_radius(r_moon_re)) * M_EARTH, 0.5 * mp_kg)
    per_m = 2 * np.pi * np.sqrt(a_m**3 / (G * (mp_kg + M_m))) / 86400
    tau, Om, inc = rng.uniform(), rng.uniform(-10, 10) % 180, rng.uniform(80, 100)
    r_m = r_moon_re * R_EARTH / R_star
    common = (g["u1"], g["u2"], R_star, g["P"], g["aR"], g["k"], g["b"], 0.0, 0.0, g["T0"], 0.0, mp_kg)

    def factor(t, cad=None):
        """Flux ratio planet+moon / planet-only at the given times, averaged over each exposure."""
        t = np.ascontiguousarray(t, dtype=float)
        cad = np.full(t.size, 120.0) if cad is None else np.asarray(cad, float)
        from exomoons.transit import exposure_factor
        k = exposure_factor(cad)
        off = (np.arange(k) + 0.5 - k / 2) / k
        ts = np.ascontiguousarray((t[:, None] + off[None, :] * (cad[:, None] / 86400)).ravel())
        _, _, ft = pandora.pandora_flux(*common, r_m, per_m, tau, Om, inc, 0.0, 0.0, M_m, g["P"], k, 0.0, 1.0, ts)
        _, _, f0 = pandora.pandora_flux(*common, 0.0, per_m, tau, Om, inc, 0.0, 0.0, 0.0, g["P"], k, 0.0, 1.0, ts)
        return np.asarray(ft) / np.asarray(f0)

    info = dict(r_moon_re=r_moon_re, a_frac=a_frac, a_moon_rp=a_m / (g["k"] * R_star), M_moon_me=M_m / M_EARTH,
                per_moon_d=per_m, tau=tau, Omega=Om, i_moon=inc,
                moon_depth_ppm=1e6 * r_m**2)
    return factor, info


def recovery_diagnostics(info, result):
    """Report support and continuous parameter errors separately from a trigger.

    Period ratios are raw, with aliases retained. Radius means Rmoon/Rstar.
    These medians describe the selected first-look run only.
    """
    if not info.get("r_moon_re"):
        return {}
    truth = dict(r_moon=np.sqrt(info["moon_depth_ppm"]*1e-6),
                 M_moon=info["M_moon_me"]*M_EARTH, per_moon=info["per_moon_d"])
    out = {}
    for key, value in truth.items():
        lo, hi = (result.get("prior_"+key+suffix) for suffix in ("_lo","_hi"))
        if lo is not None and hi is not None and np.isfinite([lo,hi]).all():
            out[key+"_in_prior"] = bool(lo <= value <= hi)
        median = result.get("moon_"+key+"_med")
        if median is not None and np.isfinite(median) and value > 0:
            out[key+"_median_over_truth"] = median/value
    return out


def _job(args):
    pid, tic, g, rs, ms, mp_kg, R, f, seed = args
    rng = np.random.default_rng(seed)
    if R == 0:  # control: the same pipeline on the real light curve, no moon
        factor, info = None, dict(r_moon_re=0.0, a_frac=0.0)
    else:
        factor, info = moon_factor(g, rs, ms, mp_kg, R, f, rng)
    t0 = time.time()
    try:
        rows = search.analyse_star(tic, only={pid}, inject=factor, save=False)
        row = rows[0] if rows else dict(status="no_row")
    except Exception as e:  # noqa: BLE001
        row = dict(status=f"error: {type(e).__name__}: {e}")
    keep = ["status", "g_k", "det_skipped", "moon_tests_skipped", "n_good", "chi2_ttv", "chi2_tdv", "chi2_ttv_jk", "chi2_tdv_jk",
            "p_ttv", "p_tdv", "p_ttv_jk", "p_tdv_jk", "oc_rms_min",
            "ose_snr", "ose_fap", "ose_z", "ose_n_ctrl", "ose_amp_ppm", "dlnz", "det_candidate", "jk_passed",
            "det_interesting", "beta"]
    return dict(pid=pid, tic=tic, seed=seed, wall_s=time.time() - t0, **info, **recovery_diagnostics(info,row),
                **{k: row.get(k) for k in keep})


def plan(targets, radii=RADII, fracs=FRACS, n_real=3, seed=42):
    jobs = []
    for pid in targets:
        s = json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())["row"]
        g = {k[2:]: v for k, v in s.items() if k.startswith("g_")}
        mp_kg = s["mp_used_me"] * M_EARTH
        rp_m = g["k"] * s["rs"] * R_SUN
        R_H = hill_radius(g, s["ms"], mp_kg)
        jobs.append((pid, int(s["tic"]), g, s["rs"], s["ms"], mp_kg, 0.0, 0.0, seed + len(jobs)))
        for R in radii:
            if R * R_EARTH > 0.7 * rp_m:  # nominal planning envelope
                continue
            for f in fracs:
                if f * R_H < 2.5 * rp_m:  # inside the Roche limit
                    continue
                for j in range(n_real):
                    jobs.append((pid, int(s["tic"]), g, s["rs"], s["ms"], mp_kg, R, f,
                                 seed + len(jobs)))
    return jobs


def choose_targets(df, n=12):
    """Priority planets (>= 4 R_earth, P >= 10 d, Tmag <= 12) with a full analysis, spread evenly over
    a sensitivity proxy (noise per transit over the square root of the number of good transits).
    Stars whose data products were rescaled to one depth (dilution.correct) are left out: the moon is
    injected before that step, so the rescaling would also amplify the injected signal."""
    rescaled = df.get("dil_applied", pd.Series(False, index=df.index)).fillna(False).astype(bool)
    q = df[(df.status == "ok") & df.priority & (df.n_good >= 4) & df.ose_snr.notna() & ~rescaled].copy()
    q["proxy"] = q.sigma_ppm * q.beta / np.sqrt(q.n_good)
    q = q.sort_values("proxy").reset_index(drop=True)
    if len(q) <= n:
        return q.pid.tolist()
    idx = np.unique(np.round(np.linspace(0, len(q) - 1, n)).astype(int))
    return q.loc[idx, "pid"].tolist()


def run(targets, workers=14, **kw):
    search._init()
    jobs = plan(targets, **kw)
    print(f"{len(jobs)} injections on {len(targets)} planets", flush=True)
    search.warmup()
    out, t0 = [], time.time()
    with ProcessPoolExecutor(workers, initializer=search._init) as ex:
        futs = [ex.submit(_job, j) for j in jobs]
        for i, fut in enumerate(as_completed(futs), 1):
            out.append(fut.result())
            if i % 50 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
                pd.DataFrame(out).to_csv(RESULTS / "injections.csv", index=False)
    df = pd.DataFrame(out)
    df.to_csv(RESULTS / "injections.csv", index=False)
    return df


if __name__ == "__main__":
    import sys
    warnings.filterwarnings("ignore")
    run(sys.argv[1:])
