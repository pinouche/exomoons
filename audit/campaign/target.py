"""Resumable exploratory follow-up under inherited cuts."""
from run import BASE, mission, out, ref, search
import sys, json, traceback, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import pandas as pd
from exomoons import vet
from kepler_end_to_end import signals, physical_bounds
from gauntlet_v2_e2e import _parts_run, SHARED

priority = {"tess":["TOI-139.01","TOI-4505.01"],"kepler":["KOI-3444.01"]}[mission]


def plan():
    rows = {}
    def add(pid,key):
        rows.setdefault(pid,[]).append(key)
    for pid in priority:
        add(pid,"priority")
    d=pd.read_csv(Path("results_corrected")/mission/"candidates_diagnostics.csv")
    for p in d.loc[d.status.eq("survivor"),"pid"]:
        add(p,"survivor")
    for r in pd.read_csv(ref/"v2/real_records.csv").itertuples():
        if isinstance(r.record,str):
            m=json.loads(r.record)
            for k in SHARED:
                if (m.get("dlnz_"+k) or 0)>=3 and m.get("cand_"+k)==False:
                    add(r.pid,"shared_"+k)
    s=pd.read_csv(ref/"search_results.csv",low_memory=False)
    for p in s.loc[s.status.eq("ok") & s.g_success.eq(False),"pid"]:
        add(p,"optimizer")
    d=pd.read_csv(ref/"candidates.csv",low_memory=False)
    for p in d.loc[d.depth_missing_sigma.gt(5),"pid"]:
        add(p,"depth")
    from collections import Counter
    print(mission,len(rows),Counter(k for l in rows.values() for k in l))
    with (out/"targets.json").open("x") as f:
        json.dump(rows,f,indent=2)


def save(path,data):
    tmp=path.with_suffix(".tmp")
    tmp.write_text(json.dumps(search._jsonable(data),default=str))
    tmp.replace(path)


def work(pid):
    dest=out/"exploratory"/search.safe_name(pid)
    dest.mkdir(parents=True,exist_ok=True)
    if (dest/"done.json").exists():
        return
    try:
        search._init()
        print("start",pid,flush=True)
        product=search.OUT/search.safe_name(pid)/"summary.json"
        if not product.exists():
            if pid in priority:
                for _ in range(720):
                    if product.exists():
                        break
                    time.sleep(10)
                if not product.exists():
                    raise TimeoutError(pid)
            else:
                tic=int(search._G["planets"].set_index("pid").loc[pid,"tic"])
                search.analyse_star(tic,only={pid})
        r=json.loads(product.read_text())["row"]
        assert r["pid"]==pid
        if r["status"]!="ok" or r.get("det_skipped"):
            save(dest/"done.json",dict(row=r,stage="incomplete"))
            return
        tab=pd.read_csv(ref/"search_results_ranked.csv",usecols=lambda k:k in ("pid","ecc_cat","ttv_flag"))
        r.update(tab.set_index("pid").loc[pid].to_dict())
        r=signals(r,json.loads((out/"calibration.json").read_text()))
        old,new=bool(r["sig_pandora_old"]),bool(r["sig_pandora"])
        other=any(r["sig_"+k] for k in ("ttv","tdv","ose"))
        if not (old or new or other):
            save(dest/"done.json",dict(row=r,stage="no signal"))
            return
        c=vet._context(pid)
        c["row"]=r
        v=vet.vet_base(pid,c)
        print(pid,r.get("dlnz"),v.get("depth_missing_sigma"),old,new,other,flush=True)
        save(dest/"base.json",dict(row=r,quick=v))
        from exomoons import gauntlet2 as g2
        def cache(fn,i):
            def call(*args):
                path=dest/(args[i]+".json")
                if not path.exists():
                    save(path,fn(*args))
                return json.loads(path.read_text())
            return call
        a,b=g2.run_part,vet.vet_pandora_part
        try:
            g2.run_part,vet.vet_pandora_part=cache(a,0),cache(b,1)
            gone=_parts_run(pid,c,v,old,new,diff_only=False)
        finally:
            g2.run_part,vet.vet_pandora_part=a,b
        m={**r,**v,**physical_bounds(r,c["trans"].to_dict("records")),
           "det_warnings_vet":v.get("det_warnings"),"pandora_cancelled":",".join(gone),
           "pandora_checks":"run" if old or new else "no Pandora signal"}
        scores={g:vet.screen_flags(dict(m,sig_pandora=s),gauntlet=g) if s or other else [["no signal"],[]]
                for g,s in [("v1",old),("v2",new)]}
        save(dest/"done.json",dict(row=m,stage="screen",scores=scores))
        print(pid,scores,flush=True)
    except Exception:
        save(dest/"error.json",dict(error=traceback.format_exc()))
        traceback.print_exc()


if __name__=="__main__":
    if sys.argv[2]=="plan":
        plan()
    else:
        pids=list(json.loads((out/"targets.json").read_text()))
        if sys.argv[2]=="main":
            pids=pids[len(priority):]
        if sys.argv[2]=="top":
            pids=priority
        with ProcessPoolExecutor(max_workers=int(sys.argv[3])) as pool:
            list(pool.map(work,pids))
