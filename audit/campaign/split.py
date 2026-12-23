"""Remove cross-survey matches to development and reserve hosts before looking at outcomes."""
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
import pandas as pd
import json

base=Path("validation_387a0b8")
def positions(m,ids):
    a=pd.read_csv(base/m/"planets.csv",low_memory=False).drop_duplicates("tic").set_index("tic")
    q=a.loc[sorted(ids)]
    r,v=np.radians(q.ra),np.radians(q.dec)
    return np.c_[np.cos(v)*np.cos(r),np.cos(v)*np.sin(r),np.sin(v)]


occupied=[]
for m in ("kepler","tess"):
    ids=json.loads((base/m/"excluded.json").read_text())
    occupied.extend(positions(m,ids))
for m in ("kepler","tess"):
    path=base/m
    blocked=cKDTree(occupied)
    pool=json.loads((path/"pool.json").read_text())
    ids=[int(k) for k in pool]
    coords=dict(zip(sorted(ids),positions(m,ids)))
    hosts=[]
    for tic in ids:
        if blocked.query(coords[tic])[0]>10/206265:
            hosts.append(tic)
            occupied.append(coords[tic])
            blocked=cKDTree(occupied)
        if len(hosts)==100:
            break
    assert len(hosts)==100
    plan=json.loads((path/"reserved.json").read_text())
    old={x["tic"] for x in plan}
    assert len({x["seed"] for x in plan})==len(plan)==1000
    rng=np.random.default_rng(20261219)
    for i,p in enumerate(plan):
        tic=hosts[i%100]
        pid,P,cells=pool[str(tic)]
        R,F=cells[(i//100)%len(cells)]
        p.update(pid=pid,tic=tic,shift=float(P*rng.uniform(.15,.85)),radius=R,frac=F)
    print(m,"replaced",len(old-set(hosts)))
    with (path/"prospective.json").open("x") as f:
        json.dump(plan,f,indent=1)
