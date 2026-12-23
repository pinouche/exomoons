"""One trial per work item. Baseline and guarded fits use separate interpreters."""
import fcntl
import hashlib
import json
import sys
import time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed
from types import SimpleNamespace
import numpy as np

sys.path.insert(0,str(Path("audit/paired_robustness").resolve()))
guard = sys.argv[2]=="guard"
if guard:
    import replay
    from replay import v
else:
    sys.path.insert(0,str(Path("audit/campaign").resolve()))
    import validate as v
from train import write
from exomoons import vet,search

if guard != hasattr(search,"guard_cosine"):
    raise RuntimeError("Incorrect interpreter")
root=v.BASE/"robustness"/v.mission
store=v.BASE/"shared"/v.mission
jobs=[(p,mode) for p in v.plan for mode in v.modes]


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def key(p,mode):
    return f'{p["seed"]}-{mode}.json'


def label(p,mode):
    return f'moon:{p["radius"]}:{p["frac"]}' if mode=="moon" else mode


def save_window(path,c,p,mode):
    # The two changed fits consume only kept photometry, geometry and prior warnings.
    fields=("time","cadence_s","sector","flux")
    arrays={k:getattr(c["lcd"],k)[c["keep"]] for k in fields}
    meta=dict(design=p,mode=mode,g=c["g"],warnings=c["extra"].get("det_warnings"),
              planet={k:getattr(c["p"],k) for k in ("rs","ms","mp_me","mp_source")})
    tmp=path.with_suffix(".tmp")
    with tmp.open("wb") as f:
        np.savez(f,meta=json.dumps(search._jsonable(meta)),**arrays)
    tmp.replace(path)


def load_window(path,p,mode):
    with np.load(path,allow_pickle=False) as data:
        meta=json.loads(str(data["meta"]))
        if meta["design"]!=p or meta["mode"]!=mode:
            raise ValueError("Wrong trial window")
        lcd=SimpleNamespace(**{k:data[k] for k in data.files if k!="meta"})
    return dict(p=SimpleNamespace(**meta["planet"]),g=meta["g"],lcd=lcd,
                keep=np.ones(len(lcd.time),bool),extra=dict(det_warnings=meta["warnings"]))


def baseline(task):
    p,mode=task
    name=key(*task)
    path=v.dest/name
    window=(store/"windows"/name).with_suffix(".npz")
    if path.exists():
        return
    def callback(c):
        d=v.evaluate(c)
        if any(s.get("trigger") for s in d["scores"].values()):
            save_window(window,c,p,mode)
        return d
    a=v.job((p["pid"],p["shift"],p["seed"],label(*task),v.ctx.loc[p["pid"]].to_dict()),
            diagnostic=callback)
    if "save_window" in a.get("traceback",""):
        raise RuntimeError("Failed to persist a trial window")
    for k in list(a):
        if k.startswith("sig_"):
            del a[k]
    write(path,dict(design=p,result=a))


def score(m):
    # Same vote logic as audit/campaign/validate.evaluate after the measurements.
    old,new=bool(m["sig_pandora_old"]),v.g2.sig_pandora_v2(m)
    other=any(m["sig_"+k] for k in ("ttv","tdv","ose"))
    scores={}
    for rule in v.rules:
        trigger=old if rule=="v1" else new
        flags=["no signal"]
        if trigger or other:
            flags,_=vet.screen_flags(dict(m,sig_pandora=trigger),gauntlet="v2" if rule=="v2" else "v1")
            if rule=="hybrid" and trigger and v.g2.consistency_verdict(m)=="untestable":
                flags.append("untestable: insufficient consistency information")
        status=v.verdict_status(flags)
        parts=v.SHARED+(["aligned_s"] if rule=="v2" else v.OLD_ONLY)
        if m.get("moon_tests_skipped") or m.get("cons_error") or any(
                isinstance(m.get("error_"+part),str) and m["error_"+part] for part in parts):
            status="errored"
        scores[rule]=dict(trigger=trigger,auxiliary=other,flags=flags,status=status)
    return scores


def replace_cosine(m,result):
    # Drop every field of the old cosine fit, including failure and retry metadata.
    return {**{k:x for k,x in m.items() if not (k.endswith("_cosine") or k.startswith("cosine_"))},
            **result}


def companion(task):
    p,mode=task
    name=key(*task)
    path=root/"results"/name
    if path.exists():
        return
    src=v.dest/name
    window=(store/"windows"/name).with_suffix(".npz")
    trial=json.loads(src.read_text())
    a=trial["result"]
    if trial["design"]!=p or (a["pid"],a["mode"],a["seed"],a["shift_d"])!=(
            p["pid"],label(*task),p["seed"],p["shift"]):
        raise ValueError("Mismatched placement")
    d=a.get("diagnostic",{})
    if not d or (any(s.get("trigger") for s in d["scores"].values()) and not window.exists()):
        # Pre-optimization triggers have no window. Recompute them via the full original companion.
        replay.trial(task)
        return
    if any(s.get("trigger") for s in d["scores"].values()):
        m=d["record"]
        if score(m)!=d["scores"]:
            # Fail closed on unexpected vote differences by falling back to the untouched runner.
            replay.trial(task)
            return
        c=load_window(window,p,mode)
        cosine=vet.vet_pandora_part(p["pid"],"cosine",c)
        d["record"]=replace_cosine(m,cosine)
        d["scores"]=score(d["record"])
        d["timing"]=vet.vet_pandora_part(p["pid"],"timing",c)
    write(path,dict(trial,shared_sha256=sha(src)))


def execute(workers):
    store.mkdir(exist_ok=True,parents=True)
    (store/"windows").mkdir(exist_ok=True)
    lockfile=root/"worker.lock" if guard else store/"baseline.lock"
    with lockfile.open("a") as lock:
        fcntl.flock(lock,fcntl.LOCK_EX|fcntl.LOCK_NB)
        run(workers)


def run(workers):
    if guard:
        while not replay.ready():
            time.sleep(60)
        replay.freeze()
    else:
        v.freeze()
    config=dict(baseline=sha(v.dest/"protocol_300.json"),
                code={f.name:sha(f) for f in Path("audit/fast_pair").glob("*.py")})
    if guard:
        config["guard"]=sha(root/"protocol.json")
    path=store/("guard.json" if guard else "baseline.json")
    if path.exists() and json.loads(path.read_text())!=config:
        raise RuntimeError("Optimization protocol changed")
    write(path,config)
    print("Verified",v.mission,sys.argv[2],workers,"workers",flush=True)
    with ProcessPoolExecutor(max_workers=workers,initializer=v.configure) as pool:
        if not guard:
            list(pool.map(v.host,v.hosts))
        dest=root/"results" if guard else v.dest
        pending=[j for j in jobs if not (dest/key(*j)).exists()]
        n=len(jobs)-len(pending)
        print(n,"of",len(jobs),"already saved",flush=True)
        while pending:
            batch=[j for j in pending if not guard or (v.dest/key(*j)).exists()]
            if not batch:
                time.sleep(30)
                continue
            futures=[pool.submit(companion if guard else baseline,j) for j in batch]
            for f in as_completed(futures):
                f.result()
                n+=1
                print("Completed",n,flush=True)
            pending=[j for j in pending if not (dest/key(*j)).exists()]
    if guard:
        while not all((v.dest/key(*j)).exists() for j in jobs):
            time.sleep(30)
        replay.freeze()


if __name__=="__main__":
    execute(int(sys.argv[3]))
