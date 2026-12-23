"""Non-prospective checks for the shared computation."""
from engine import *
import tempfile
from unittest.mock import patch
import pandas as pd

def check_windows(folder):
    pid={"kepler":"KOI-94.03","tess":"TOI-139.01"}[v.mission]
    search._init()
    c=vet._context(pid)
    p={"pid":pid,"seed":123}
    save_window(folder/"context.npz",c,p,"moon")
    rebuilt=load_window(folder/"context.npz",p,"moon")
    from exomoons.gauntlet2 import window_likelihood
    for kw in [None,dict(method="cosine")]:
        def materialize(context):
            like,lc,priors,grp,t0=window_likelihood(context,prep_kw=kw)
            return [like.time,like.inv_var,like.data,grp,t0,lc["in_window"]]
        for x,y in zip(materialize(c),materialize(rebuilt)):
            np.testing.assert_array_equal(x,y)
    print(pid,"timing and cosine grids, data, masks and inverse variances identical",flush=True)


def check_votes():
    n=0
    for path in (v.out/"exploratory").glob("*/done.json"):
        a=json.loads(path.read_text())
        if a["stage"]!="screen":
            continue
        m=a["row"]
        s=score(m)
        for name in ["v1","v2"]:
            assert a["scores"][name][0]==s[name]["flags"],(path,name)
        n+=1
    print(v.mission,n,"exploratory screens reproduced",flush=True)


def check_callback(folder):
    import engine
    p,mode=jobs[0]
    host=SimpleNamespace(rs=1.,ms=1.,mp_me=100.,mp_source="synthetic")
    lcd=SimpleNamespace(**{x:np.ones(40) for x in ("time","cadence_s","sector","flux")})
    c=dict(p=host,g={},extra={},lcd=lcd,keep=np.ones(40,bool))
    m=dict(pid=p["pid"],status="ok",sig_pandora_old=True,sig_ttv=False,sig_tdv=False,sig_ose=False,
           dlnz_cosine=10,cand_cosine=True,jk_passed_cosine=True)
    def fake_job(args,diagnostic):
        return dict(pid=p["pid"],seed=p["seed"],mode=label(p,mode),shift_d=p["shift"],diagnostic=diagnostic(c))
    def flags(r,gauntlet):
        return ([],[]) if r.get("cand_cosine") else (["failed"],[])
    def fit(pid,part,ctx):
        assert len(ctx["lcd"].flux)==40
        return dict(dlnz_cosine=-3,cand_cosine=False) if part=="cosine" else dict(dlnz_timing=4)
    for sub in ("windows","results","baseline"):
        (folder/sub).mkdir()
    with patch.object(engine,"store",folder),patch.object(engine,"root",folder), \
         patch.object(v,"dest",folder/"baseline"),patch.object(v,"job",fake_job), \
         patch.object(v,"ctx",pd.DataFrame(index=[p["pid"]]),create=True), \
         patch.object(v,"evaluate",lambda c:dict(record=m,scores=score(m))), \
         patch.object(vet,"screen_flags",flags),patch.object(vet,"vet_pandora_part",fit):
        baseline((p,mode))
        companion((p,mode))
        d=json.loads((folder/"results"/key(p,mode)).read_text())["result"]["diagnostic"]
        assert d["scores"]["v1"]["status"]=="rejected"
        assert "jk_passed_cosine" not in d["record"] and d["timing"]["dlnz_timing"]==4
        assert json.loads((folder/"baseline"/key(p,mode)).read_text())["result"]["diagnostic"]["scores"]["v1"]["status"]=="pass"
    print("Mock paired trial passed",flush=True)


if __name__=="__main__":
    with tempfile.TemporaryDirectory() as tmp:
        check_votes()
        check_callback(Path(tmp))
        check_windows(Path(tmp))
