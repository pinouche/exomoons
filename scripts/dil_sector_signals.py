"""Do the strong Pandora signals survive when every sector is put on one transit depth (EXOMOONS_DIL=sector)?

Among the full-archive Pandora signals, 36 % fit a moon whose period divides the planet's (P / P_moon within 0.05 of
a whole number; chance ~10 %), 46 % above ln B 30. Such a moon sits in the same place at every transit of a sector,
so it can fit depth differences between sectors. This reruns the search's detection stage (star_setup +
analyse_planet, the same calls as kepler_end_to_end.py) for each signal above LNB_MIN twice: with the depth
correction of the runs so far ("group") and in sector mode, and records ln B, the jackknife and the moon period.
Signals whose moon period does not divide the planet's are the control: the correction should change them less.

Usage: EXOMOONS_RUN=all2 dil_sector_signals.py OUT.csv WORKERS [LNB_MIN=30]   (resumable)
       EXOMOONS_RUN=all2 dil_sector_signals.py OUT.csv WORKERS targets
           -> the same for the end-to-end injection targets (e2e_targets.csv) without a moon: the no-moon controls
              of the injection comparison (scripts/dil_sector_compare.py)
"""
import multiprocessing as mp
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
LOCK_TOL = 0.05  # |P / P_moon - nearest whole number| below this: the moon is in the same place at every transit


def locked(P, per_moon):
    if pd.isna(P) or pd.isna(per_moon) or not (np.isfinite(P) and np.isfinite(per_moon) and per_moon > 0):
        return np.nan, None
    r = P / per_moon
    return float(r), bool(abs(r - np.round(r)) < LOCK_TOL)


def job(args):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import dilution, search
    pid, tic = args
    out = dict(pid=pid, tic=tic)
    t0 = time.time()
    try:
        search._init()
        for mode in ("group", "sector"):
            dilution.DIL_MODE = mode  # read by dilution.correct at call time
            st = search.star_setup(int(tic))
            p = st["pl"][st["pl"].pid == pid].iloc[0]
            g, why = st["fits"][pid]
            pre = f"{mode}_"
            out[pre + "dil_applied"] = bool(st["dil"].get("dil_applied"))
            out[pre + "dil_rescaled"] = st["dil"].get("dil_rescaled", "")
            out[pre + "dil_dropped"] = st["dil"].get("dil_dropped", "")
            if why != "ok":
                out[pre + "why"] = why
                continue
            keep, note = search.planet_keep(pid, st)
            res, _, _, _ = search.analyse_planet(p, g, st["lcd"], keep, note)
            ratio, lk = locked(g["P"], res.get("moon_per_moon_med", np.nan))
            out.update({pre + "dlnz": res.get("dlnz"), pre + "det_candidate": res.get("det_candidate"),
                        pre + "jk_passed": res.get("jk_passed"), pre + "per_moon_d": res.get("moon_per_moon_med"),
                        pre + "ratio": ratio, pre + "locked": lk, pre + "n_epochs": res.get("n_epochs"),
                        pre + "status": res.get("status"), pre + "det_skipped": res.get("det_skipped")})
    except Exception as e:  # noqa: BLE001
        import traceback
        out.update(error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc()[-1500:])
    out["minutes"] = (time.time() - t0) / 60
    return out


def main(outp, workers, lnb_min):
    from exomoons.config import RESULTS
    r = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    if lnb_min == "targets":
        s = r[r.pid.isin(pd.read_csv(RESULTS / "e2e_targets.csv").pid)].copy()
    else:
        selected = r.sig_pandora.eq(True) & (r.dlnz > float(lnb_min)) & r.moon_per_moon_med.notna()
        reference = os.environ.get("DIL_REFERENCE_SIGNALS")
        if reference:
            selected |= r.pid.isin(pd.read_csv(reference, usecols=["pid"]).pid)
        s = r[selected].copy()
    s["ratio0"], s["locked0"] = zip(*[locked(P, m) for P, m in zip(s.g_P, s.moon_per_moon_med)])
    done = set()
    old = pd.read_csv(outp) if outp.exists() else pd.DataFrame()
    if len(old):
        old = old[old.get("error", pd.Series(index=old.index)).isna()]
        done = set(old.pid)
    todo = s[~s.pid.isin(done)].sort_values("n_epochs", ascending=False)  # slowest first
    print(f"{len(s)} planets (selection: {lnb_min}; {int(s.locked0.eq(True).sum())} locked); "
          f"{len(todo)} to run", flush=True)
    ctx = s.set_index("pid")[["dlnz", "ratio0", "locked0", "n_sectors", "n_epochs", "frac_qlp", "period_cat"]]
    rows, t0 = ([] if not len(old) else old.to_dict("records")), time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, (q.pid, int(q.tic))) for q in todo.itertuples()]
        for i, fu in enumerate(as_completed(futs), 1):
            o = fu.result()
            o.update({f"search_{k}": v for k, v in ctx.loc[o["pid"]].items()})
            rows.append(o)
            tmp = outp.with_suffix(".tmp")
            pd.DataFrame(rows).to_csv(tmp, index=False)
            tmp.replace(outp)
            print(f"{i}/{len(futs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    print("done", flush=True)


if __name__ == "__main__":
    from exomoons.config import RESULTS
    main(RESULTS / sys.argv[1], int(sys.argv[2]), sys.argv[3] if len(sys.argv) > 3 else 30.0)
