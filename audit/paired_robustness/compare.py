"""Blind until both sets are complete. Preserve discordance and unresolved trials."""
from replay import v, jobs, key, label, root, freeze
import json
import numpy as np
import pandas as pd

versions = ("baseline","guard","guard_with_timing")
pending = ("errored","untestable")


def timed(score,timing):
    status=score.get("status","errored")
    if status!="pass" or not score.get("trigger"):
        return status
    value=timing.get("dlnz_timing")
    if timing.get("timing_status")!="ok" or value is None or not np.isfinite(value):
        return "untestable"
    return "pass" if value>=3 else "rejected"


def load(folder,p,mode):
    d=json.loads((folder/key(p,mode)).read_text())
    a=d["result"]
    if d["design"]!=p or (a["pid"],a["seed"],a["mode"],a["shift_d"])!=(
            p["pid"],p["seed"],label(p,mode),p["shift"]):
        raise ValueError(f"Unmatched trial in {folder}")
    return a


def records():
    folders=(v.dest,root/"results")
    if not all((folder/key(*task)).is_file() for folder in folders for task in jobs):
        raise RuntimeError("Both arms must have 900 completed records")
    for p,mode in jobs:
        a,b=[load(folder,p,mode) for folder in folders]
        left,right=[r.get("diagnostic",{}) for r in (a,b)]
        x,y=[d.get("record",{}) for d in (left,right)]
        timing=right.get("timing",{})
        for rule in v.rules:
            old,new=[d.get("scores",{}).get(rule,{}) for d in (left,right)]
            u,w=old.get("status","errored"),new.get("status","errored")
            check=timed(new,timing)
            # Flag rerun differences outside the intended intervention.
            changed=[k for k in set(x)|set(y) if k.startswith(("dlnz","cand_","sig_"))
                     and "cosine" not in k and str(x.get(k))!=str(y.get(k))]
            yield dict(**p,mode=mode,rule=rule,baseline=u,guard=w,guard_with_timing=check,
                       baseline_trigger=old.get("trigger"),guard_trigger=new.get("trigger"),
                       cosine_before=x.get("dlnz_cosine"),cosine_after=y.get("dlnz_cosine"),
                       excluded_points=y.get("cosine_excluded_points"),other_changes=" ".join(sorted(changed)),
                       timing=timing.get("dlnz_timing"),timing_status=timing.get("timing_status"),
                       timing_error=timing.get("timing_error"),timing_spread=timing.get("timing_spread"))


def summarize(d):
    ix=np.random.default_rng(20261220).integers(0,100,(10000,100))
    for (mode,rule),q in d.groupby(["mode","rule"]):
        if len(q)!=300 or q.seed.nunique()!=300 or q.tic.nunique()!=100 or not q.groupby("tic").size().eq(3).all():
            raise ValueError("Unbalanced placements")
        for before,after in [("baseline","guard"),("guard","guard_with_timing"),("baseline","guard_with_timing")]:
            x,y=q[before].eq("pass"),q[after].eq("pass")
            a,b=q[before].isin(pending),q[after].isin(pending)
            diff=(y.astype(int)-x.astype(int)).groupby(q.tic).mean().to_numpy()
            lo,hi=np.quantile(diff[ix].mean(axis=1),[.025,.975]) if np.ptp(diff)>0 else (np.nan,np.nan)
            yield dict(mode=mode,rule=rule,before=before,after=after,n=len(q),
                       passes_before=x.sum(),passes_after=y.sum(),pending_before=a.sum(),pending_after=b.sum(),
                       gained=(~x&y&~a).sum(),lost=(x&~y&~b).sum(),delta=diff.mean(),low95=lo,high95=hi,
                       worst_delta=y.mean()-(x|a).mean(),best_delta=(y|b).mean()-x.mean(),
                       paired_other_changes=q.other_changes.ne("").sum())


if __name__=="__main__":
    freeze()
    d=pd.DataFrame(records())
    q=pd.DataFrame(summarize(d))
    d.to_csv(root/"paired.csv",index=False)
    q.to_csv(root/"comparison.csv",index=False)
    print("Paired comparison saved",root,flush=True)
