"""Recompute conditional on frozen input tables. Run from repository root."""
import os
import sys
import json
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor

BASE = Path("validation_387a0b8").resolve()
mission = sys.argv[1]
out = BASE / mission
run = dict(tess="all2_rerun", kepler="kepler2_rerun", multi="all2_rerun")[mission]
ref = Path("results_" + run)
for key in list(os.environ):
    if key.startswith("EXOMOONS_"):
        del os.environ[key]
os.environ.update(EXOMOONS_RUN=run, EXOMOONS_RESULTS_DIR=str(out),
                  EXOMOONS_MANIFEST=str(out/"manifest.csv"), EXOMOONS_GAUNTLET="v2" if mission!="multi" else "v1")
sys.path.insert(0,str(Path("scripts").resolve()))
from exomoons import search
assert search.RESULTS == out


def first(pid):
    search._init()
    tic = int(search._G["planets"].set_index("pid").loc[pid,"tic"])
    print("start", pid,flush=True)
    r, = search.analyse_star(tic, only={pid})
    print(pid,r["status"],r.get("dlnz"),r.get("cons_error"),flush=True)


if __name__ == "__main__":
    if mission=="multi":
        from exomoons import multi, multi_joint as j, multi_replicate as r
        assert j.PROD == r.PROD == Path("results_multi/products").resolve()
        multi.OUT=out
        j.run_timing()
        print("limits",len(j.run_moon_limits()), flush=True)
        print("replication",len(r.run()),flush=True)
    else:
        with ProcessPoolExecutor(max_workers=3) as pool:
            list(pool.map(first,sys.argv[2:]))
