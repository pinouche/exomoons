"""Plan before scoring. Read-only import against the reference run."""
import os,sys,json
from pathlib import Path
import numpy as np
import pandas as pd
mission=sys.argv[1]
for k in list(os.environ):
    if k.startswith("EXOMOONS_"):
        del os.environ[k]
os.environ["EXOMOONS_RUN"]={"tess":"all2_rerun","kepler":"kepler2_rerun"}[mission]
sys.path.insert(0,str(Path("scripts").resolve()))
from gauntlet_v2_e2e import clean_hosts, NEW_RADII
from gauntlet_v2_validate import development_hosts
from exomoons import search, inject, gauntlet2 as g2
from exomoons.physics import R_SUN, R_EARTH, M_EARTH
ref=search.RESULTS
out=Path("validation_387a0b8")/mission
d=pd.read_csv(ref/"search_results_ranked.csv",low_memory=False)
by=d.set_index("pid").tic
used=set(development_hosts(d))
opened=set()
for f in (ref/"v2").glob("holdout*/protocol.json"):
    opened.update(int(r["tic"]) for r in json.loads(f.read_text())["plan"])
def stars(pids):
    return set(map(int,by.loc[list(set(pids))]))
targets=stars(json.loads((out/"targets.json").read_text()))
for name in ["recovery_test","controls_summary","candidates_diagnostics"]:
    used.update(stars(pd.read_csv(Path("results_corrected")/mission/(name+".csv")).pid))
used.update(opened|targets)
eligible=d[clean_hosts(d)&d.pid.isin(g2.confirmed_pids())&~d.tic.isin(targets|opened)]
rng=np.random.default_rng(20261218)
groups={"development":{}, "reserved":{}}
for p in eligible.sort_values("pid").sample(frac=1,random_state=20261218).itertuples():
    pool=groups["development" if int(p.tic) in used else "reserved"]
    if p.tic in pool:
        continue
    r=json.loads((search.OUT/search.safe_name(p.pid)/"summary.json").read_text())["row"]
    assert p.tic==r["tic"]
    g={k[2:]:v for k,v in r.items() if k.startswith("g_")}
    rp=g["k"]*r["rs"]*R_SUN
    hill=inject.hill_radius(g,r["ms"],r["mp_used_me"]*M_EARTH)
    cells=[(R,F) for R in NEW_RADII for F in inject.FRACS if R*R_EARTH<=.7*rp and F*hill>=2.5*rp]
    if cells:
        rng.shuffle(cells)
        pool[int(p.tic)]=(p.pid,g["P"],cells)
print(mission,"excluded prior holdout",len(opened),"eligible", {k:len(v) for k,v in groups.items()})
assert not set(groups["development"])&set(groups["reserved"])
with (out/"pool.json").open("x") as f:
    json.dump(groups["reserved"],f)
if "pool" in sys.argv:
    sys.exit(0)
for name,pool in groups.items():
    plan=[]
    hosts=list(pool)[:100]
    if hosts:
        for i in range(1000):
            tic=hosts[i%len(hosts)]
            pid,P,cells=pool[tic]
            R,F=cells[(i//len(hosts))%len(cells)]
            plan.append(dict(tic=tic,pid=pid,radius=R,frac=F,seed=int(rng.integers(10**6,2**30)),
                             shift=float(P*rng.uniform(.15,.85))))
    with (out/(name+".json")).open("x") as f:
        json.dump(plan,f,indent=1)
with (out/"excluded.json").open("x") as f:
    json.dump(sorted(used),f)
