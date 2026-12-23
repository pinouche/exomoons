"""Small deterministic invariants. Does not fit or inspect prospective outcomes."""
import json
import numpy as np
import pandas as pd
from synthetic import blocked
import validate as v
from score import summary
from train import plan as development

assert v.rank.GAUNTLET=="v2"
assert v.search.GAUNTLET=="v2"
assert v.switches==json.loads((v.out/"v2/decisions_v2.json").read_text())["on"]
assert not {p["tic"] for p in development}.intersection(v.hosts.values())
assert len(set(v.hosts.values()))==100
x=np.array([.303,2.,.303])
y=np.zeros_like(x)
u=np.array([.303,2.,-.303])
area=blocked(x,y,.07,u,y,.07)
assert area[1]==0 and abs(area[2]-2*area[0])<1e-12
assert np.max(abs(area-blocked(x,y,.07,u,y,.07,512)))<3e-5
data=pd.DataFrame([dict(**p,mode="moon",rule="v1",passed=False,pending=i==0,detected=False,pandora_trigger=False,pass_with_trigger=False)
                   for i,p in enumerate(v.plan)])
stats=summary(data).iloc[0]
assert stats.lower==0 and stats.upper==1/300 and abs(stats.star_upper95-(1-.05**.01))<1e-12
assert np.isnan(stats.boot_high)
print(v.mission,"checks passed",area)

assert {s["status"] for s in v.evaluate({"row":{"status":"few_transits"}})["scores"].values()}=={"errored"}
