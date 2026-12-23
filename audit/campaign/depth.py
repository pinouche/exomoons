"""Isolate the depth check, holding saved ephemeris, timing and beta fixed."""
from run import ref,out,search
import json
from concurrent.futures import ProcessPoolExecutor
import pandas as pd
from exomoons import vet


def check(pair):
    pid,old=pair
    folder=ref/"search"/search.safe_name(pid)
    try:
        row=json.loads((folder/"summary.json").read_text())["row"]
        st=search.star_setup(int(row["tic"]))
        keep,_=search.planet_keep(pid,st)
        g={k[2:]:v for k,v in row.items() if k.startswith("g_")}
        c=dict(row=row,st=st,lcd=st["lcd"],keep=keep,g=g,trans=pd.read_csv(folder/"transits.csv"))
        d=vet.depth_check(c)
        return dict(pid=pid,old=old,**d)
    except Exception as e:
        return dict(pid=pid,old=old,error=repr(e))


if __name__=="__main__":
    df=pd.read_csv(ref/"candidates.csv",low_memory=False)
    sample=df.loc[df.depth_missing_sigma.gt(5)].set_index("pid").depth_missing_sigma
    with ProcessPoolExecutor(max_workers=2,initializer=search._init) as pool:
        results=pd.DataFrame(pool.map(check,sample.items()))
    results.to_csv(out/"depth_only.csv",index=False)
    print(len(results),results.depth_missing_sigma.le(5).sum(),results.depth_missing_sigma.isna().sum())
