"""Per-target false-alarm rate (after Heller & Hippke 2024 and Kipping et al. 2022): inject the planet's own
best-fit transit, without a moon, at other orbital phases of the real light curve (the real transits masked), rerun
Pandora's planet+moon vs planet-only test, and count how often noise alone gives a moon (ln B > 3 with the jackknife
passed), and how often that 'moon' also survives the aligned test and shows evidence outside the transit. Each fake
gets its own first-pass cadence rejection, recomputed with the mask at the fake transit.
Usage: planet_only_fpr.py OUT.csv N_PER_TARGET WORKERS PID [PID ...]"""
import json
import multiprocessing as mp
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def planet_factor(g, rs, ms, mp_kg, shift):
    """Planet-only transit (Pandora with a zero-radius, massless moon) at the ephemeris shifted by `shift` days."""
    import pandoramoon as pandora
    from exomoons.physics import R_SUN
    common = (g["u1"], g["u2"], rs * R_SUN, g["P"], g["aR"], g["k"], g["b"], 0.0, 0.0, g["T0"] + shift, 0.0, mp_kg)

    def factor(t, cad):
        t = np.ascontiguousarray(t, dtype=float)
        cad = np.asarray(cad, float)
        k = 5 if cad.max() >= 600 else 1
        off = (np.arange(k) + 0.5 - k / 2) / k
        ts = np.ascontiguousarray((t[:, None] + off[None, :] * (cad[:, None] / 86400)).ravel())
        _, _, f0 = pandora.pandora_flux(*common, 0.0, 1.0, 0.0, 0.0, 90.0, 0.0, 0.0, 0.0, g["P"], k, 0.0, 1.0, ts)
        return np.asarray(f0)
    return factor


def job(args):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import search, vet
    from exomoons import transit as tr
    from exomoons.config import CLIP_RUN_MAX_S
    from exomoons.physics import M_EARTH
    pid, shift, seed = args
    t0 = time.time()
    out = dict(pid=pid, shift_d=shift, seed=seed)
    try:
        c = vet._context(pid)
        p, g, lcd, keep, row = c["p"], c["g"], c["lcd"], c["keep"], c["row"]
        half = float(row.get("fit_halfwidth_d") or 2 * g["T14"]) + g["T14"]
        real = np.abs(tr.phase(lcd.time, g["T0"], g["P"])) < half
        fac = planet_factor(g, p.rs, p.ms, row["mp_used_me"] * M_EARTH, shift)(lcd.time, lcd.cadence_s)
        lc2 = lcd.select(np.ones(len(lcd), bool))
        lc2.flux = lcd.flux * fac
        g2 = dict(g, T0=g["T0"] + shift)
        p2 = p.copy()
        p2["t0"] = p.t0 + shift
        # the fake gets its own first pass (mask moved to the fake transit, on the injected flux), as the search
        # would have made it had the transit been there: reusing the real transits' cadence rejection spared the
        # fakes the holes it cut beside the real transits (Kepler-318 c deep-dive, results_kepler/k318c)
        st = c["st"]
        pl2 = st["pl"].copy()
        pl2.loc[pl2.pid == pid, "t0"] = p.t0 + shift
        _, _, ok_fake = search.first_pass_trend(lc2, pl2, st["durs"], CLIP_RUN_MAX_S)
        keep2 = search.planet_keep(pid, dict(st, ok0=ok_fake))[0] & ~real
        out["n_rejected_fake"] = int((~ok_fake).sum())
        res, rows, o, extra = search.analyse_planet(p2, g2, lc2, keep2, [], seed=seed)
        out.update({k: res.get(k) for k in ["status", "n_epochs", "n_good", "dlnz", "det_candidate", "jk_passed",
                                            "moon_per_moon_med", "moon_r_moon_med",
                                            "moon_M_moon_over_M_planet_med"]})
        if res.get("det_candidate") and rows is not None:
            cc = dict(p=p2, g=g2, lcd=lc2, keep=keep2, trans=pd.DataFrame(rows), row=res)
            out.update(vet._massless_moon(cc, aligned=True))
            out.update(vet._outside_transit(cc))
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"
    out["minutes"] = (time.time() - t0) / 60
    return out


if __name__ == "__main__":
    from exomoons import search
    from exomoons.config import RESULTS
    outname, n, workers, pids = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4:]
    rng = np.random.default_rng(int(__import__('os').environ.get('FPR_SEED', '7')))
    jobs = []
    for pid in pids:
        P = float(json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())["row"]["g_P"])
        for i in range(n):
            jobs.append((pid, float(rng.uniform(0.15, 0.85) * P), int(__import__('os').environ.get('FPR_SEED', '7')) * 1000 + i))
    print(f"{len(jobs)} planet-only injections on {len(pids)} planets", flush=True)
    rows, t0 = [], time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, j) for j in jobs]
        for i, fut in enumerate(as_completed(futs), 1):
            rows.append(fut.result())
            if i % 10 == 0 or i == len(jobs):
                pd.DataFrame(rows).to_csv(RESULTS / outname, index=False)
                print(f"{i}/{len(jobs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(RESULTS / outname, index=False)
    for pid, s in d.groupby("pid"):
        cand = s.det_candidate.fillna(False).astype(bool)
        al = s.get("cand_aligned", pd.Series(False, index=s.index)).fillna(False).astype(bool)
        wi = s.get("cand_wing", pd.Series(False, index=s.index)).fillna(False).astype(bool)
        print(f"{pid}: {len(s)} planet-only injections; false moons {int(cand.sum())} ({cand.mean():.1%}); "
              f"of those passing the aligned test {int((cand & al).sum())}, outside the transit {int((cand & wi).sum())}",
              flush=True)
