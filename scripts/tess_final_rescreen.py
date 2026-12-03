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


def rank_search():
    from exomoons import rank
    from exomoons.config import RESULTS
    df = rank.add_context(pd.read_csv(RESULTS / "search_results.csv", low_memory=False))
    df, cal = rank.calibrate(df)
    df = rank.select(df)
    df.to_csv(RESULTS / "search_results_ranked.csv", index=False)
    import json
    (RESULTS / "calibration.json").write_text(json.dumps(cal, indent=1))
    cand = df[df.n_channels > 0].sort_values(["n_channels", "dlnz"], ascending=False)
    print(f"calibration {cal}; {len(cand)} planets with >= 1 signal", flush=True)
    return cand


def screen_base(workers, changed=None):
    from exomoons import rank, vet
    from exomoons.config import RESULTS
    for f in ["search_results_ranked.csv", "vetting_raw.csv", "candidates.csv", "calibration.json"]:
        backup = RESULTS / f.replace(".", "_before_final.", 1)
        if changed is None and (RESULTS / f).exists() and not backup.exists():
            shutil.copy(RESULTS / f, backup)
    vet.VET.mkdir(parents=True, exist_ok=True)
    cand = rank_search()
    # Keep the published pre-depth cohort observable, including its wings. A
    # depth rejection must not cancel a test used to define that comparison.
    parts = ["wide", "aligned", "drop2", "drop1", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp", "wing"]
    if changed is None:
        v = rank.vet_all(cand, workers, rerun_all=True, parts=parts)
    else:
        done = pd.read_csv(RESULTS / "candidates_before_depth.csv", low_memory=False).set_index("pid")
        previous = pd.read_csv(RESULTS / "vetting_before_depth.csv", low_memory=False)
        # A changed calibration can move timing-only signals across the threshold. Measurements
        # are reusable only for unchanged raw light curves with the same applicable Pandora checks.
        use = (~cand.tic.isin(changed) & cand.pid.isin(done.index)
               & cand.sig_pandora.eq(cand.pid.map(done.sig_pandora)))
        v = previous[previous.pid.isin(cand.loc[use, "pid"])]
        if len(v) != int(use.sum()):
            raise ValueError("Missing previously completed raw vetting on unchanged targets")
        print(f"Keeping {len(v)} fresh vetting records, running {sum(~use)} new or affected signals", flush=True)
        if (~use).any():
            additional = rank.vet_all(cand[~use], workers, rerun_all=True, parts=parts)
            v = pd.concat([v, additional], ignore_index=True)
    v.to_csv(RESULTS / "vetting_before_depth.csv", index=False)
    rank.combine(cand, v, out_name="candidates_before_depth.csv")


def screen_depth(workers):
    from exomoons import rank
    from exomoons.config import RESULTS
    before = pd.read_csv(RESULTS / "candidates_before_depth.csv", low_memory=False)
    df = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    cand = df[df.n_channels > 0].sort_values(["n_channels", "dlnz"], ascending=False)
    v = pd.read_csv(RESULTS / "vetting_before_depth.csv")
    pids = before.loc[before.survives & before.sig_pandora, "pid"]
    depth = []
    with ProcessPoolExecutor(workers) as ex:
        futures = {ex.submit(rank._vet_part, pid, "depth"): pid for pid in pids}
        for future in as_completed(futures):
            depth.append(dict(pid=futures[future], **future.result()))
    if depth:
        depth = pd.DataFrame(depth)
        depth.to_csv(RESULTS / "depth_rerun_survivors.csv", index=False)
        # wide_priors is already recorded by the ordinary screening.
        v = v.merge(depth.drop(columns="wide_priors", errors="ignore"), on="pid", how="left", validate="one_to_one")
    v.to_csv(RESULTS / "vetting_raw.csv", index=False)
    m = rank.combine(cand, v)
    print(m[m.survives][["pid", "pl_name", "dlnz", "dlnz_aligned", "dlnz_gp", "dlnz_wing", "strong"]].to_string(index=False))


def screen(workers):
    screen_base(workers)
    screen_depth(workers)


def refresh_coverage(workers):
    from exomoons.config import MANIFEST, RESULTS
    if MANIFEST.resolve() != (RESULTS / "lightcurve_manifest.csv").resolve():
        raise ValueError("Use the corrected light-curve manifest for coverage refits")
    audit = pd.read_csv(RESULTS / "lightcurve_product_audit.csv")
    changed = set(audit.loc[audit.accepted_points.gt(0), "tic"])
    fresh = pd.read_csv(RESULTS / "search_added_photometry.csv").set_index("pid")
    survey = pd.read_csv(RESULTS / "search_results.csv", low_memory=False).set_index("pid")
    if not survey.loc[fresh.index, "n_sectors"].eq(fresh.n_sectors).all():
        raise ValueError("The new photometry still needs to be merged into the raw survey")
    screen_base(workers, changed=changed)


if __name__ == "__main__":
    {"research": research, "screen": screen, "screen-base": screen_base,
     "screen-depth": screen_depth, "refresh-coverage": refresh_coverage}[sys.argv[1]](int(sys.argv[2]))
