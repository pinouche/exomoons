"""Bring the TESS full-archive run to the final standard of the Kepler study (EXOMOONS_RUN=all2, a copy of all):
  research  search again every planet with room for a moon whose result the two search fixes can change: hosts
            below 0.9 solar masses (fit windows were too narrow there before search.prep_kw_for) and planets with
            fewer per-transit fits than transits with data (the per-transit fits required 20 points per window,
            which drops short transits in 10- and 30-min full-frame data); merge the rows into search_results.csv
  screen    recalibrate, select signals, and screen every signal with every rerun (rerun_all, aligned test first,
            cosine / SAP / simultaneous GP / outside-the-transit), then the flags with the moon-aware depth rule
The previous tables are kept as *_before_final.csv. Usage: tess_final_rescreen.py research|screen WORKERS"""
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


def research(workers):
    from exomoons import search
    from exomoons.config import RESULTS
    r = pd.read_csv(RESULTS / "search_results.csv", low_memory=False)
    if not (RESULTS / "search_results_before_final.csv").exists():
        shutil.copy(RESULTS / "search_results.csv", RESULTS / "search_results_before_final.csv")
    r = pd.read_csv(RESULTS / "search_results_before_final.csv", low_memory=False)
    import numpy as np

    from exomoons.config import ROOT
    first = ROOT / "results_all" / "search"  # the first run's per-transit tables (results_all2/search is rewritten)

    def dropped(pid, ne):
        f = first / search.safe_name(pid) / "transits.csv"
        return bool(f.exists() and np.isfinite(ne) and sum(1 for _ in open(f)) - 1 < ne)
    base = r[(r.status == "ok") & r.moon_tests_skipped.isna()]
    sel = base[(base.ms < 0.9) | [dropped(p, n) for p, n in zip(base.pid, base.n_epochs)]]
    groups = {int(t): list(g.pid) for t, g in sel.groupby("tic")}
    print(f"{len(groups)} stars, {len(sel)} planets to search again", flush=True)
    # resumable: stars already in the partial output (saved every 50 stars) are not searched again
    part = RESULTS / "search_lowmass_rerun.csv"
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
            if i % 50 == 0 or i == len(futs):
                pd.DataFrame(rows).to_csv(RESULTS / "search_lowmass_rerun.csv", index=False)
                print(f"{i}/{len(futs)} stars  {(time.time() - t0) / 60:.1f} min", flush=True)
    new = pd.DataFrame(rows)
    new.to_csv(RESULTS / "search_lowmass_rerun.csv", index=False)
    ok = new[new.pid.isin(sel.pid)]
    merged = pd.concat([r[~r.pid.isin(ok.pid)], ok], ignore_index=True)
    merged.to_csv(RESULTS / "search_results.csv", index=False)
    print(f"merged {len(ok)} re-searched planets; status: {ok.status.value_counts().to_dict()}", flush=True)


def screen(workers):
    from exomoons import rank, vet
    from exomoons.config import RESULTS
    for f in ["search_results_ranked.csv", "vetting_raw.csv", "candidates.csv", "calibration.json"]:
        shutil.copy(RESULTS / f, RESULTS / f.replace(".", "_before_final.", 1))
    vet.PANDORA_PARTS = ["wide", "aligned", "drop2", "drop1", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp", "wing"]
    df = rank.add_context(pd.read_csv(RESULTS / "search_results.csv", low_memory=False))
    df, cal = rank.calibrate(df)
    df = rank.select(df)
    df.to_csv(RESULTS / "search_results_ranked.csv", index=False)
    import json
    (RESULTS / "calibration.json").write_text(json.dumps(cal, indent=1))
    cand = df[df.n_channels > 0].sort_values(["n_channels", "dlnz"], ascending=False)
    print(f"calibration {cal}; {len(cand)} planets with >= 1 signal", flush=True)
    v = rank.vet_all(cand, workers, rerun_all=True)
    v.to_csv(RESULTS / "vetting_raw.csv", index=False)
    m = rank.combine(cand, v)
    print(m[m.survives][["pid", "pl_name", "dlnz", "dlnz_aligned", "dlnz_gp", "dlnz_wing", "strong"]].to_string(index=False))


if __name__ == "__main__":
    {"research": research, "screen": screen}[sys.argv[1]](int(sys.argv[2]))
