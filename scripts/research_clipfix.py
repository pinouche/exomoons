"""Search again, with the first-pass clipping fix (config.CLIP_RUN_MAX_S), every planet of the current run that
first_pass_check.py found changed by it (restored cadences within reach of its fit windows), and merge the rows into
search_results.csv (the previous file kept as search_results_before_clipfix.csv). Planets already searched with
the fix (one planet id per line in the optional file SKIP_DONE, e.g. TESS planets of the final re-search done after
the fix) are not searched again. Resumable (partial output search_clipfix_rerun.csv, saved every 20 stars).
Usage: research_clipfix.py WORKERS [SKIP_DONE_PIDS.txt]"""
import shutil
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
    from exomoons.config import CLIP_RUN_MAX_S, RESULTS
    assert CLIP_RUN_MAX_S is not None, "run with EXOMOONS_RUN=kepler2 or all2"
    workers = int(sys.argv[1])
    skip = set()
    if len(sys.argv) > 2:
        skip = {x.strip() for x in open(sys.argv[2]).read().splitlines() if x.strip()}
    chk = pd.read_csv(RESULTS / "first_pass_check.csv", low_memory=False)
    sel = chk[chk.check.eq("ok") & (chk.n_restored_near > 0) & ~chk.pid.astype(str).isin(skip)]
    groups = {int(t): list(g.pid) for t, g in sel.groupby("tic")}
    print(f"{len(sel)} planets on {len(groups)} stars to search again with the clipping fix "
          f"({len(skip)} planets listed as already searched with it)", flush=True)
    part = RESULTS / "search_clipfix_rerun.csv"
    rows = pd.read_csv(part, low_memory=False).to_dict("records") if part.exists() else []
    done = {int(x["tic"]) for x in rows if x.get("pid") != "?"}
    rows = [x for x in rows if int(x["tic"]) in done]
    groups = {t: g for t, g in groups.items() if t not in done}
    print(f"{len(done)} stars already done, {len(groups)} to go", flush=True)
    search._init()
    search.warmup()
    t0 = time.time()
    with ProcessPoolExecutor(workers, initializer=search._init) as ex:
        futs = [ex.submit(job, (t, g)) for t, g in groups.items()]
        for i, f in enumerate(as_completed(futs), 1):
            rows.extend(f.result())
            if i % 20 == 0 or i == len(futs):
                pd.DataFrame(rows).to_csv(part, index=False)
                print(f"{i}/{len(futs)} stars  {(time.time() - t0) / 60:.1f} min", flush=True)
    new = pd.DataFrame(rows)
    new.to_csv(part, index=False)
    if not (RESULTS / "search_results_before_clipfix.csv").exists():
        shutil.copy(RESULTS / "search_results.csv", RESULTS / "search_results_before_clipfix.csv")
    r = pd.read_csv(RESULTS / "search_results_before_clipfix.csv", low_memory=False)
    ok = new[new.pid.isin(sel.pid)]
    merged = pd.concat([r[~r.pid.isin(ok.pid)], ok], ignore_index=True)
    merged.to_csv(RESULTS / "search_results.csv", index=False)
    if (RESULTS / "search_p10.csv").exists():  # Kepler: kepler_rank.py copies search_p10.csv over search_results.csv
        if not (RESULTS / "search_p10_before_clipfix.csv").exists():
            shutil.copy(RESULTS / "search_p10.csv", RESULTS / "search_p10_before_clipfix.csv")
        merged.to_csv(RESULTS / "search_p10.csv", index=False)
    print(f"merged {len(ok)} re-searched planets; status: {ok.status.value_counts().to_dict()}", flush=True)
