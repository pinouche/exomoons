"""Kepler injection-recovery with validation of the moon-specific vetting tests.

For every injected moon (and one no-moon control per planet) the whole search runs on the light curve with the
moon multiplied in. Where Pandora recovers the moon (det_candidate), the aligned massless-moon test (with its
refit without the strongest transit) and the outside-the-transit test run on the same injected light curve, so
we learn how many real moons each test keeps. Usage: kepler_inject.py OUT.csv WORKERS PID [PID ...]"""
import multiprocessing as mp
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def job(args):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import inject, search, vet
    pid, tic, g0, rs, ms, mp_kg, R, f, seed = args
    t0 = time.time()
    out = dict(pid=pid, tic=tic, seed=seed, r_moon_re=R, a_frac=f)
    try:
        search._init()
        if R > 0:
            factor, info = inject.moon_factor(g0, rs, ms, mp_kg, R, f, np.random.default_rng(seed))
            out.update(info)
        else:
            factor = None
        st = search.star_setup(tic, inject=factor)
        p = st["pl"][st["pl"].pid == pid].iloc[0]
        g, why = st["fits"][pid]
        out["fit_status"] = why
        if why != "ok":
            return out
        keep, note = search.planet_keep(pid, st)
        res, rows, o, extra = search.analyse_planet(p, g, st["lcd"], keep, note)
        for k in ["status", "n_epochs", "n_good", "dlnz", "det_candidate", "jk_passed", "p_ttv", "p_tdv", "ose_z",
                  "ose_fap", "ose_n_ctrl", "beta"]:
            out[k] = res.get(k)
        if res.get("det_candidate") and rows is not None:
            c = dict(p=p, g=g, lcd=st["lcd"], keep=keep, trans=pd.DataFrame(rows), row=res)
            out.update(vet._massless_moon(c, aligned=True))
            out.update(vet._outside_transit(c))
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"
    out["minutes"] = (time.time() - t0) / 60
    return out


if __name__ == "__main__":
    from exomoons import inject, search
    from exomoons.config import RESULTS
    outname, workers, targets = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
    search._init()
    jobs = inject.plan(targets)
    print(f"{len(jobs)} injection runs on {len(targets)} planets", flush=True)
    rows, t0 = [], time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, j) for j in jobs]
        for i, fut in enumerate(as_completed(futs), 1):
            rows.append(fut.result())
            if i % 20 == 0 or i == len(jobs):
                pd.DataFrame(rows).to_csv(RESULTS / outname, index=False)
                print(f"{i}/{len(jobs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    pd.DataFrame(rows).to_csv(RESULTS / outname, index=False)
    print("done", flush=True)
