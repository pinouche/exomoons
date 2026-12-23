"""Unblind only after every planned trial has a recorded outcome."""
from validate import plan, modes, rules, dest, freeze
import json
import numpy as np
import pandas as pd
from scipy.stats import beta


def collect():
    if any(not (dest/f'{p["seed"]}-{mode}.json').is_file() for p in plan for mode in modes):
        raise RuntimeError("Wait for all 900 records before scoring")
    records=[]
    for p in plan:
        for mode in modes:
            path=dest/f'{p["seed"]}-{mode}.json'
            data=json.loads(path.read_text())
            if data["design"]!=p:
                raise ValueError(path)
            a=data["result"]
            expected=f'moon:{p["radius"]}:{p["frac"]}' if mode=="moon" else mode
            if (a["pid"],a["mode"],a["seed"],a["shift_d"])!=(p["pid"],expected,p["seed"],p["shift"]):
                raise ValueError(path)
            for name in rules:
                s=a.get("diagnostic",{}).get("scores",{}).get(name,{})
                status=s.get("status","errored")
                records.append(dict(**p,mode=mode,rule=name,status=status,passed=status=="pass",
                                    pending=status in ("errored","untestable"),
                                    detected=bool(s.get("trigger") or s.get("auxiliary")),
                                    pandora_trigger=bool(s.get("trigger")),
                                    pass_with_trigger=status=="pass" and bool(s.get("trigger")),
                                    dlnz=a.get("dlnz"),stage=a.get("stage"),
                                    **{k:x for k,x in a.items() if k.endswith(("_in_prior","_median_over_truth"))}))
    return pd.DataFrame(records)


def summary(d):
    # Every star carries three placements. Keep paired resampling indices across modes and rules.
    rng=np.random.default_rng(20261218)
    ix=rng.integers(0,100,(10000,100))
    groups=[]
    for (mode,rule),q in d.groupby(["mode","rule"]):
        g=q.groupby("tic",sort=True)
        assert len(q)==300 and len(g)==100 and g.size().eq(3).all()
        rates=g.passed.mean().to_numpy()
        lo,hi=np.quantile(rates[ix].mean(axis=1),[.025,.975])
        hits=int(np.sum(rates>0))
        groups.append(dict(mode=mode,rule=rule,n=len(q),detections=int(q.detected.sum()),
                           pandora_triggers=int(q.pandora_trigger.sum()),
                           passes_with_trigger=int(q.pass_with_trigger.sum()),
                           passed=int(q.passed.sum()),unresolved=int(q.pending.sum()),
                           lower=q.passed.mean(),upper=(q.passed|q.pending).mean(),
                           boot_low=lo if rates.std()>0 else np.nan,
                           boot_high=hi if rates.std()>0 else np.nan,
                           stars_with_pass=hits,star_upper95=beta.ppf(.95,hits+1,100-hits) if hits<100 else 1.))
    return pd.DataFrame(groups)


if __name__=="__main__":
    freeze()
    d=collect()
    q=summary(d)
    d.to_csv(dest/"placements_300.csv",index=False)
    q.to_csv(dest/"rates_300.csv",index=False)
    print(q.to_string(index=False))
