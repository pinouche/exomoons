"""Small deterministic tests of the revised depth veto and archived timing inputs."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from exomoons import vet, multi_joint as joint, multi_replicate as replication

for n in (20,80,160,320):
    depth = np.random.default_rng(42).standard_normal((10000,n))+2
    s = np.sort(depth)
    old = (s[:,n//2:].mean(1)/1.49-s[:,:n//2].mean(1))/np.sqrt((1+1/1.49**2)*2/n)
    new = np.array([max(vet.depth_contrasts(d,np.ones(n))) for d in depth])
    print("depth",n,"original half only",sum(old>5),"new both directions",sum(new>5),flush=True)

root = Path("results_multi")
timing = pd.read_csv(root/"transit_times_all.csv")
cal = json.loads((root/"timing_calibration.json").read_text())
stars = pd.read_csv(root/"sample.csv").set_index("pid")
archived = pd.read_csv(root/"moon_limits.csv").set_index(["pid","A"],verify_integrity=True)
pairs = []
for s in replication.signals():
    pid, inst = s["pid"],s["instr"]
    if (pid,inst) not in archived.index:
        continue
    ref = replication.load_summary(pid,inst)
    ref["ms"] = stars.loc[pid,"ms"] if pid in stars.index else np.nan
    t = timing[(timing.pid==pid)&(timing.instr!=inst)]
    e = t.err*t.instr.map(lambda k:cal.get(k,{}).get("scale",1.))
    amp = joint.timing_amplitude_limit(t.n,t.tc,e,ref["g_P"]/s["moon"]["per_moon"])
    updated = joint.moon_vs_limits(s["moon"],ref,dict(timing_amp95_d=amp,s95_d=np.nan,A95_ppm=np.nan))
    pairs.append((archived.loc[(pid,inst),"mass_excluded"],updated["mass_excluded"] if updated["mass_testable"] else "unknown"))
print("mass exclusions from archived inputs")
print(pd.DataFrame(pairs,columns=["old","new"]).value_counts())
