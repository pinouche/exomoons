"""The depth checks (vet.depth_check: depth steps between quarters, depth by Kepler season, missing transits) on
every planet of the current run that reached the moon tests, to calibrate the seasonal-depth rule on planets with
and without signals before it is used. Resumable. Usage: depth_season_controls.py WORKERS -> RESULTS/depth_checks_all.csv"""
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

warnings.filterwarnings("ignore")


def one(pid):
    from exomoons import vet
    try:
        c = vet._context(pid)
        return dict(pid=pid, **vet.depth_check(c))
    except Exception as e:  # noqa: BLE001
        return dict(pid=pid, error=f"{type(e).__name__}: {e}")


if __name__ == "__main__":
    from exomoons import search
    from exomoons.config import RESULTS
    workers = int(sys.argv[1])
    r = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    sel = r[(r.status == "ok") & r.dlnz.notna()]
    out_f = RESULTS / "depth_checks_all.csv"
    rows = pd.read_csv(out_f).to_dict("records") if out_f.exists() else []
    done = {x["pid"] for x in rows}
    todo = [p for p in sel.sort_values("tic").pid if p not in done]
    print(f"{len(sel)} planets, {len(todo)} to do", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, initializer=search._init) as ex:
        futs = [ex.submit(one, p) for p in todo]
        for i, f in enumerate(as_completed(futs), 1):
            rows.append(f.result())
            if i % 200 == 0 or i == len(futs):
                pd.DataFrame(rows).to_csv(out_f, index=False)
                print(f"{i}/{len(futs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    pd.DataFrame(rows).to_csv(out_f, index=False)
