"""Generate fresh host products then fit timing and consistency on development stars."""
from run import search, out, ref, mission, run
import sys, json, traceback, hashlib
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import pandas as pd
from exomoons import rank, gauntlet2 as g2
from gauntlet_v2_controls import job
from gauntlet_v2_calibrate import fit_calibration, statistic_values, strong_moons

root=out/"training"
root.mkdir(exist_ok=True)
plan=json.loads((out/"development.json").read_text())
hosts={p["pid"]:p["tic"] for p in plan}


def write(path,data):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(search._jsonable(data),default=str,indent=1))
    tmp.replace(path)


def baseline(pid):
    path=search.OUT/search.safe_name(pid)/"summary.json"
    if not path.exists():
        print("fit",pid,flush=True)
        search._init()
        search.analyse_star(hosts[pid],only={pid})
    row=json.loads(path.read_text())["row"]
    assert row["pid"]==pid and row["tic"]==hosts[pid]
    return row


def diagnostic(c):
    r=c["row"]
    if r.get("dlnz") is not None and r["dlnz"]>=3 and (c["extra"] or {}).get("det_best"):
        return g2.consist_part(c)
    return {}


def trial(p):
    path=root/f'{p["seed"]}.json'
    if path.exists():
        return json.loads(path.read_text())
    pid=p["pid"]
    print("trial",pid,p["seed"],flush=True)
    mode=f'moon:{p["radius"]}:{p["frac"]}'
    data=job((pid,p["shift"],p["seed"],mode,{}),diagnostic=diagnostic)
    if "diagnostic" in data:
        data.update(data.pop("diagnostic"))
        data["stage"]="detection"
    write(path,dict(data,tic=p["tic"]))
    if data["stage"]=="error":
        print(data["why"],flush=True)
    return json.loads(path.read_text())


if __name__=="__main__":
    assert len(set(p["seed"] for p in plan))==len(plan)
    assert not set(hosts.values()) & {p["tic"] for p in json.loads((out/"reserved.json").read_text())}
    with ProcessPoolExecutor(max_workers=int(sys.argv[2])) as pool:
        rows=pd.DataFrame(pool.map(baseline,hosts))
        good=rows.loc[rows.status.eq("ok")]
        _,timing=rank.calibrate(good)
        write(root/"timing.json",timing)
        print(timing,flush=True)
        d=pd.DataFrame(pool.map(trial,plan))
    if d.stage.eq("error").any():
        raise ValueError("Unresolved development errors. Inspect trial records.")
    cal=fit_calibration(d)
    m=strong_moons(d)
    stats=statistic_values(m,cal)
    write(root/"fit.json",dict(cal,mission=mission,run=run,n_stars=int(m.tic.nunique()),
                               testable_hosts={k:int(m.loc[stats[k].notna(),"tic"].nunique()) for k in stats}))
    print(cal)
