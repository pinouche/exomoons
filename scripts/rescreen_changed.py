"""Rank the current run's search results again and screen only the signals whose search changed (planets listed
in CHANGED.csv, e.g. search_clipfix_rerun.csv) or that are new signals, keeping the other signals' vetting rows
(their light curves and search results are unchanged, and every rerun is seeded). Previous tables are kept as
*_before_<TAG>.csv. Usage: rescreen_changed.py WORKERS CHANGED.csv TAG"""
import json
import shutil
import sys
import warnings

import pandas as pd

warnings.filterwarnings("ignore")

if __name__ == "__main__":
    from exomoons import rank, vet
    from exomoons.config import RESULTS
    workers, changed_f, tag = int(sys.argv[1]), sys.argv[2], sys.argv[3]
    vet.PANDORA_PARTS = ["wide", "aligned", "drop2", "drop1", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp", "wing"]
    for f in ["search_results_ranked.csv", "vetting_raw.csv", "candidates.csv", "calibration.json"]:
        shutil.copy(RESULTS / f, RESULTS / f.replace(".", f"_before_{tag}.", 1))
    changed = set(pd.read_csv(RESULTS / changed_f, low_memory=False).pid.astype(str))
    df = rank.add_context(pd.read_csv(RESULTS / "search_results.csv", low_memory=False))
    df, cal = rank.calibrate(df)
    df = rank.select(df)
    df.to_csv(RESULTS / "search_results_ranked.csv", index=False)
    (RESULTS / "calibration.json").write_text(json.dumps(cal, indent=1))
    cand = df[df.n_channels > 0].sort_values(["n_channels", "dlnz"], ascending=False)
    old = pd.read_csv(RESULTS / f"vetting_raw_before_{tag}.csv", low_memory=False)
    need = cand.pid.isin(changed) | ~cand.pid.isin(old.pid)
    print(f"calibration {cal}; {len(cand)} planets with >= 1 signal; screening {int(need.sum())} "
          f"({int((need & cand.pid.isin(changed)).sum())} re-searched, {int((need & ~cand.pid.isin(changed)).sum())} "
          f"new signals), keeping {int((~need).sum())}", flush=True)
    v_new = rank.vet_all(cand[need], workers, rerun_all=True)
    v = pd.concat([old[old.pid.isin(cand.pid[~need])], v_new], ignore_index=True)
    v.to_csv(RESULTS / "vetting_raw.csv", index=False)
    m = rank.combine(cand, v)
    was = pd.read_csv(RESULTS / f"candidates_before_{tag}.csv", low_memory=False).set_index("pid").survives
    m = m.set_index("pid")
    was = was.reindex(m.index).fillna(False).astype(bool)
    print("new survivors:", list(m.index[m.survives & ~was]), "\nlost survivors:", list(m.index[~m.survives & was]))
    print("survivors:", list(m.index[m.survives]))
