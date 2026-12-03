"""Kepler search over the P >= 10 d sample and the cool giants: per star, only the sample's planets are analysed
(the star's other planets are still fitted, to mask their transits). Every star is searched with the fit windows
sized by its own mass (search.prep_kw_for); the first giants-only run (before that fix) is kept in
results_kepler/superseded/. Usage: kepler_search.py WORKERS"""
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

warnings.filterwarnings("ignore")


def job(args):
    tic, only = args
    from exomoons import search
    try:
        return search.analyse_star(tic, only=set(only))
    except Exception as e:  # noqa: BLE001
        return [dict(tic=tic, pid="?", status=f"error: {type(e).__name__}: {e}", traceback=traceback.format_exc()[-2000:])]


if __name__ == "__main__":
    from exomoons import search
    from exomoons.config import RESULTS
    workers = int(sys.argv[1])
    s = pd.concat([pd.read_csv(RESULTS / f) for f in ["sample_p10.csv", "sample_giants.csv", "sample_k22extra.csv", "sample_k22second.csv"]
                   if (RESULTS / f).exists()]).drop_duplicates("pid")
    done_tics = set()  # everything is searched again with the corrected fit windows (stellar mass)
    complete = set(search.complete_tics())
    groups = {int(t): list(g.pid) for t, g in s.groupby("tic") if int(t) not in done_tics and int(t) in complete}
    missing = sorted(set(s.tic.astype(int)) - complete - done_tics)
    print(f"{len(groups)} stars to search ({sum(len(v) for v in groups.values())} planets); "
          f"{len(missing)} stars without complete data", flush=True)
    search._init()
    search.OUT.mkdir(parents=True, exist_ok=True)
    search.warmup()
    rows, t0 = [], time.time()
    out = RESULTS / "search_p10.csv"
    with ProcessPoolExecutor(workers, initializer=search._init) as ex:
        futs = [ex.submit(job, (t, g)) for t, g in groups.items()]
        for i, fut in enumerate(as_completed(futs), 1):
            rows.extend(fut.result())
            if i % 100 == 0 or i == len(futs):
                pd.DataFrame(rows).to_csv(out, index=False)
                print(f"{i}/{len(futs)} stars  {(time.time() - t0) / 60:.1f} min", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(out, index=False)
    print(df.status.value_counts().head(10), flush=True)
