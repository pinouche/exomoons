"""Which planets of the current run (EXOMOONS_RUN) the first-pass clipping fix (config.CLIP_RUN_MAX_S) changes:
for every star with a planet that reached the moon tests, the first-pass trend is computed once and the cadences
the fix restores (long runs above the trend, see search.long_runs) are counted within reach of each planet's
transits: its Pandora fit windows plus 12 transit durations, the stretch that Pandora's detrending and noise
estimate use. A planet with any restored cadence there is searched again (tess_final_rescreen / kepler_research).
Resumable. Usage: first_pass_check.py WORKERS   -> RESULTS/first_pass_check.csv"""
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
REACH_T14 = 12.0


def check_star(args):
    tic, rows = args
    from exomoons import lc as lcmod, search
    from exomoons import transit as tr
    from exomoons.config import CLIP_RUN_MAX_S
    out = []
    try:
        pl = search._G["planets"][search._G["planets"].tic == tic]
        lcd = lcmod.load(tic, search._G["manifest"])
        if lcd is None or pl.empty:
            return [dict(pid=r["pid"], tic=tic, check="no data") for r in rows]
        durs = {p.pid: search.catalog_duration(p) for p in pl.itertuples()}
        t = lcd.time
        flat0, sig0, ok_old = search.first_pass_trend(lcd, pl, durs, None)
        restored = search.long_runs(t, lcd.cadence_s, flat0, sig0, CLIP_RUN_MAX_S)
        cad = np.broadcast_to(np.asarray(lcd.cadence_s, float), t.shape)
        for r in rows:
            reach = r["fit_halfwidth_d"] + REACH_T14 * r["g_T14"]
            near = np.abs(tr.phase(t, r["g_T0"], r["g_P"])) < reach
            win = np.abs(tr.phase(t, r["g_T0"], r["g_P"])) < r["fit_halfwidth_d"]
            out.append(dict(pid=r["pid"], tic=tic, check="ok", n_cad=len(t), n_rejected_old=int((~ok_old).sum()),
                            n_restored=int(restored.sum()), n_restored_near=int((restored & near).sum()),
                            n_restored_window=int((restored & win).sum()),
                            h_restored_window=float(cad[restored & win].sum() / 3600),
                            n_epochs_restored_window=int(len(np.unique(np.round(
                                (t[restored & win] - r["g_T0"]) / r["g_P"]))))))
    except Exception as e:  # noqa: BLE001
        return [dict(pid=r["pid"], tic=tic, check=f"error: {type(e).__name__}: {e}",
                     traceback=traceback.format_exc()[-1500:]) for r in rows]
    return out


if __name__ == "__main__":
    from exomoons import search
    from exomoons.config import CLIP_RUN_MAX_S, RESULTS
    assert CLIP_RUN_MAX_S is not None, "run with EXOMOONS_RUN=kepler2 or all2"
    workers = int(sys.argv[1])
    r = pd.read_csv(RESULTS / "search_results.csv", low_memory=False)
    sel = r[(r.status == "ok") & r.g_P.notna() & r.fit_halfwidth_d.notna()]
    if "moon_tests_skipped" in sel:
        sel = sel[sel.moon_tests_skipped.isna()]
    out_f = RESULTS / "first_pass_check.csv"
    done = pd.read_csv(out_f, low_memory=False) if out_f.exists() else pd.DataFrame(columns=["pid", "tic", "check"])
    done = done[done.check.eq("ok") | done.check.eq("no data")]
    groups = {int(t): g[["pid", "g_T0", "g_P", "g_T14", "fit_halfwidth_d"]].to_dict("records")
              for t, g in sel[~sel.pid.isin(done.pid)].groupby("tic")}
    print(f"{sel.tic.nunique()} stars, {len(sel)} planets; {len(groups)} stars to check", flush=True)
    rows = done.to_dict("records")
    t0 = time.time()
    with ProcessPoolExecutor(workers, initializer=search._init) as ex:
        futs = [ex.submit(check_star, (t, g)) for t, g in groups.items()]
        for i, f in enumerate(as_completed(futs), 1):
            rows.extend(f.result())
            if i % 100 == 0 or i == len(futs):
                pd.DataFrame(rows).to_csv(out_f, index=False)
                print(f"{i}/{len(futs)} stars  {(time.time() - t0) / 60:.1f} min", flush=True)
    d = pd.DataFrame(rows)
    d.to_csv(out_f, index=False)
    ok = d[d.check.eq("ok")]
    print(f"checked {len(ok)} planets; errors {int(d.check.str.startswith('error').sum())}; "
          f"with restored cadences near transits: {int((ok.n_restored_near > 0).sum())}, "
          f"inside the fit windows: {int((ok.n_restored_window > 0).sum())}", flush=True)
