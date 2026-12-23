"""Full paired experiment. The development fit is mandatory. No unblinding in workers."""
from run import BASE,out,mission,ref,run,search
import json,sys,hashlib,subprocess
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
import numpy as np
from exomoons import vet,rank,gauntlet2 as g2
from gauntlet_v2_e2e import OLD_ONLY,SHARED
from gauntlet_v2_controls import job
from gauntlet_v2_score import verdict_status
from kepler_end_to_end import signals,physical_bounds
from train import write,diagnostic

dest=out/"paired"
train=out/"training"
amendment=out/"amendment_300.json"
spec=json.loads(amendment.read_text())
source=(out/"prospective.json").read_bytes()
plan=spec["placements"]
from collections import Counter
counts=Counter(p["tic"] for p in plan)
if (spec["mission"]!=mission or hashlib.sha256(source).hexdigest()!=spec["original_plan_sha256"]
        or plan!=json.loads(source)[:300] or len(counts)!=100 or set(counts.values())!={3}
        or len({p["seed"] for p in plan})!=300):
    raise ValueError("Invalid 300-placement amendment")
hosts={p["pid"]:p["tic"] for p in plan}
modes=("moon","constant","transit")
rules=("v1","v2","hybrid")
switches=dict(epoch=True,z=False,group=False,bump=False,aligned_s=True,als_cons=False,cap=False)


def configure():
    global timing,ctx
    timing=json.loads((train/"timing.json").read_text())
    g2.load_calibration(json.loads((train/"fit.json").read_text()))
    g2.set_decisions(switches)
    ctx=pd.read_csv(ref/"search_results_ranked.csv",usecols=lambda k:k in ("pid","ecc_cat","ttv_flag")).set_index("pid")


def host(pid):
    path=search.OUT/search.safe_name(pid)/"summary.json"
    if not path.exists():
        search._init()
        search.analyse_star(hosts[pid],only={pid})
    row=json.loads(path.read_text())["row"]
    assert row["pid"]==pid and row["tic"]==hosts[pid]


def evaluate(c):
    if c["row"].get("status")!="ok" or not np.isfinite(g2._num(c["row"].get("dlnz"))):
        return dict(record=c["row"],scores={rule:dict(status="errored",flags=["unavailable search"])
                                          for rule in rules})
    r=signals(c["row"],timing)
    c["row"]=r
    r.update(diagnostic(c))
    pid=r["pid"]
    old,new=bool(r["sig_pandora_old"]),g2.sig_pandora_v2(r)
    other=any(r["sig_"+k] for k in ("ttv","tdv","ose"))
    v={}
    if old or new or other:
        v=vet.vet_base(pid,c)
        if old or new:
            for part in ["aligned_s",*OLD_ONLY,*SHARED,"wing"]:
                v.update(vet.vet_pandora_part(pid,part,c))
        v.update(physical_bounds(r,c["trans"].to_dict("records")))
    m=dict(r,**v)
    m.update(det_warnings_vet=v.get("det_warnings"),pandora_cancelled="",
             pandora_checks="run" if old or new else "no Pandora signal")
    scores={}
    for rule in rules:
        trigger=old if rule=="v1" else new
        flags=["no signal"]
        if trigger or other:
            flags,_=vet.screen_flags(dict(m,sig_pandora=trigger),gauntlet="v2" if rule=="v2" else "v1")
            if rule=="hybrid" and trigger and g2.consistency_verdict(m)=="untestable":
                flags.append("untestable: insufficient consistency information")
        status=verdict_status(flags)
        if m.get("moon_tests_skipped") or m.get("cons_error") or any(
                isinstance(m.get("error_"+part),str) and m["error_"+part]
                for part in SHARED+(["aligned_s"] if rule=="v2" else OLD_ONLY)):

            status="errored"
        scores[rule]=dict(trigger=trigger,auxiliary=other,flags=flags,status=status)
    return dict(record=m,scores=scores)


def bundle(p):
    for mode in modes:
        path=dest/f'{p["seed"]}-{mode}.json'
        if path.exists():
            continue
        label=f'moon:{p["radius"]}:{p["frac"]}' if mode=="moon" else mode
        context=ctx.loc[p["pid"]].to_dict()
        a=job((p["pid"],p["shift"],p["seed"],label,context),diagnostic=evaluate)
        # Discard channel votes that job computed with the exploratory timing calibration.
        for key in list(a):
            if key.startswith("sig_"):
                del a[key]
        write(path,dict(design=p,result=a))


def freeze():
    if not (train/"fit.json").exists():
        raise RuntimeError("Development fit incomplete. Reserved data remain closed.")
    subprocess.run([sys.executable,"-B","audit/campaign/seal.py",mission],check=True)
    configure()
    cal=json.loads((train/"fit.json").read_text())
    if (timing["n_ref"]<rank.MIN_CAL or cal["n_injected"]!=1000 or
            cal["n_epoch_testable"]<50 or cal["testable_hosts"]["epoch"]<20):
        raise ValueError("Insufficient calibration support. Keep the validation set closed.")
    assert len(hosts)==100
    dest.mkdir(exist_ok=True)
    files=[train/"fit.json",train/"timing.json",out/"seal.json",amendment,*sorted(Path("audit/campaign").glob("*.py"))]
    fingerprint={str(f):hashlib.sha256(f.read_bytes()).hexdigest() for f in files}
    protocol=dict(mission=mission,run=run,on=switches,calibration_sha256=fingerprint[str(train/"fit.json")],
                  inputs=fingerprint,rules=list(rules),modes=list(modes))
    previous=dest/"protocol.json"
    digest=hashlib.sha256(previous.read_bytes()).hexdigest() if previous.exists() else None
    if digest!=spec["previous_protocol_sha256"]:
        raise ValueError("Original protocol mismatch")
    if previous.exists():
        old=json.loads(previous.read_text())
        for key in ("mission","run","on","calibration_sha256","rules","modes"):
            if old[key]!=protocol[key]:
                raise ValueError(key)
        for key,value in old["inputs"].items():
            path=Path(key)
            if path.parent==Path("audit/campaign"):
                path=BASE/"original_campaign"/path.name
            if hashlib.sha256(path.read_bytes()).hexdigest()!=value:
                raise ValueError(key)
    protocol.update(placements=300,per_host=3,original_protocol_sha256=digest)
    path=dest/"protocol_300.json"
    if not path.exists() and not previous.exists() and any(dest.glob("[0-9]*.json")):
        raise ValueError("Unbound trial records")
    if path.exists():
        if protocol!=json.loads(path.read_text()):
            raise ValueError("Protocol changed")
    else:
        write(path,protocol)


if __name__=="__main__":
    freeze()
    with ProcessPoolExecutor(max_workers=int(sys.argv[2]),initializer=configure) as pool:
        list(pool.map(host,hosts))
        for i,_ in enumerate(pool.map(bundle,plan),1):
            print("paired placements complete",i,flush=True)
