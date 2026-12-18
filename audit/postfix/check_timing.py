"""Run from repo root with .venv/bin/python -B audit/postfix/check_timing.py"""
from pathlib import Path
import numpy as np
import pandas as pd
import json
from scipy.stats import chi2
from exomoons import multi_joint as j, multi_replicate as r

out = Path(__file__).parent
root = Path("results_multi")
times = pd.read_csv(root/"transit_times_all.csv")
table = pd.read_csv(root/"timing.csv").set_index("pid")
cal = json.loads((root/"timing_calibration.json").read_text())
records=[]
def rss(t):
    x=np.column_stack([np.ones(len(t)),t.n])/t.err_c.values[:,None]
    y=(t.tc.values-t.tc.mean())/t.err_c.values
    return np.linalg.norm(y-x@np.linalg.lstsq(x,y,rcond=None)[0])**2
for pid,t in times.groupby("pid"):
    if t.n.nunique()<3: continue
    # Ground rejections already applied.
    res,_=j.timing_tests(t,cal,np.inf)
    for inst,g in t.groupby("instr"):
        u=t[t.instr!=inst]
        if u.n.nunique()<2: continue
        prev=table.loc[pid,inst+"_loio_p"]
        if not np.isfinite(prev):continue
        new=res["per_instr"][inst]["loio_p"]
        oracle=chi2.sf(max(0,rss(t)-rss(u)),len(g))
        records.append((pid,inst,prev,new,oracle,table.loc[pid,'s95_min'],res['s95_min']))
d=pd.DataFrame(records,columns=['pid','inst','prev','new','oracle','old95_min','new95_min'])
d.to_csv(out/"timing_comparison.csv",index=False)
print(pd.crosstab(d.prev<.01,d.new<.01))
print('max abs p difference',abs(d.new-d.oracle).max())
assert ((d.new<.01)==(d.oracle<.01)).all()
lim=pd.read_csv(root/'moon_limits.csv')
ms=pd.read_csv(root/'sample.csv').set_index('pid').ms
records=[]
for s in r.signals():
    pid,a,m=s["pid"],s["instr"],s["moon"]
    ref=r.load_summary(pid,a) | dict(ms=ms.loc[pid])
    g=times[(times.pid==pid)&(times.instr!=a)]
    if g.n.nunique()<3: continue
    amp=j.timing_amplitude_limit(g.n,g.tc,g.err_c,ref['g_P']/m['per_moon'])
    old=lim[(lim.pid==pid)&(lim.A==a)].iloc[0]
    sd=j.extra_scatter_limit(g.tc,g.err_c,epochs=g.n)[1]
    result=j.moon_vs_limits(m,ref,dict(A95_ppm=np.nan,s95_d=sd,timing_amp95_d=amp))
    records.append(dict(pid=pid,A=a,old_excluded=old.mass_excluded,new_excluded=result['mass_excluded'],testable=result['mass_testable'],old_s95=old.s95_d,new_s95=sd,old_me=old.M_lim_me,new_me=result['M_lim_me']))
df=pd.DataFrame(records)
df.to_csv(out/'mass_comparison.csv',index=False)
print(df.groupby(['old_excluded','testable','new_excluded']).size())
