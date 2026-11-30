"""Run one screening rerun (vet.vet_pandora_part) for given signals of the current run, merge the results into
vetting_raw.csv (previous file kept as vetting_raw_before_<part>.csv) and re-apply the flags (rank.combine).
Usage: vet_rerun_part.py PART WORKERS PID [PID ...]     (PID "edge-only": the signals whose only rejecting flag
       is a planet prior edge)"""
import shutil
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

import pandas as pd

warnings.filterwarnings("ignore")


def job(args):
    pid, part = args
    from exomoons import search, vet
    search._init()
    try:
        return dict(pid=pid, **vet.vet_pandora_part(pid, part))
    except Exception as e:  # noqa: BLE001
        return dict(pid=pid, **{f"error_{part}": f"{type(e).__name__}: {e}"})


if __name__ == "__main__":
    from exomoons import rank
    from exomoons.config import RESULTS
    part, workers, pids = sys.argv[1], int(sys.argv[2]), sys.argv[3:]
    if pids == ["edge-only"]:
        c = pd.read_csv(RESULTS / "candidates.csv", low_memory=False)
        pids = list(c.loc[c["flags"].fillna("").eq("Pandora fit at a prior edge"), "pid"])
    print(f"{part} for {len(pids)} signals: {pids}", flush=True)
    with ProcessPoolExecutor(workers) as ex:
        res = pd.DataFrame(list(ex.map(job, [(p, part) for p in pids])))
    print(res.to_string(index=False, max_colwidth=200), flush=True)
    shutil.copy(RESULTS / "vetting_raw.csv", RESULTS / f"vetting_raw_before_{part}.csv")
    v = pd.read_csv(RESULTS / "vetting_raw.csv", low_memory=False).set_index("pid")
    for col in res.columns.drop("pid"):
        if col not in v:
            v[col] = pd.Series(dtype=object)
        v[col] = v[col].astype(object)
        for _, r in res.iterrows():
            v.at[r.pid, col] = r[col]
    v.reset_index().to_csv(RESULTS / "vetting_raw.csv", index=False)
    m = rank.combine()
    print(m[m.pid.isin(pids)][["pid", "dlnz", "survives", "strong", "flags"]].to_string(index=False, max_colwidth=120))
