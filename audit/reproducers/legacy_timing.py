#!/usr/bin/env python3
"""From root run .venv/bin/python -B audit/reproducers/legacy_timing.py"""
import numpy as np
import pandas as pd
from scipy.stats import chi2
from exomoons.multi_joint import extra_scatter_limit

# Invert reported limit for the residual sum of squares. Under equal variances
# the whitened RSS after fitting a line is exactly chi-square(n-2).
for n in [3,4,5,10,20]:
    s,e=.01,.0001
    v=np.arange(n,dtype=float)**2
    A=np.column_stack([np.ones(n),np.arange(n)])
    v-=A@np.linalg.lstsq(A,v,rcond=None)[0]
    v/=np.linalg.norm(v)
    l,h=0,100
    for _ in range(35):
        q=(l+h)/2
        if extra_scatter_limit(v*np.sqrt(q*(s*s+e*e)),np.full(n,e))[1]<s:
            l=q
        else:
            h=q
    print(n,chi2.sf(q,n-2))

times=pd.read_csv("results_multi/transit_times_all.csv")
table=pd.read_csv("results_multi/timing.csv").set_index("pid")
def rss(t):
    x=np.column_stack([np.ones(len(t)),t.n])/t.err_c.values[:,None]
    y=(t.tc.values-t.tc.mean())/t.err_c.values
    return np.linalg.norm(y-x@np.linalg.lstsq(x,y,rcond=None)[0])**2
records=[]
for pid,t in times.groupby("pid"):
    if t.n.nunique()<3: continue
    for inst,g in t.groupby("instr"):
        u=t[t.instr!=inst]
        if u.n.nunique()<2: continue
        prev=table.loc[pid,inst+"_loio_p"]
        if not np.isfinite(prev):continue
        # Schur complement identity, chisq of full prediction residual.
        new=chi2.sf(max(0,rss(t)-rss(u)),len(g))
        records.append((pid,inst,prev,new))
d=pd.DataFrame(records,columns=['pid','inst','prev','new'])
print(pd.crosstab(d.prev<.01,d.new<.01))
print(d.loc[(d.prev<.01)!=(d.new<.01)].head(10))
lim=pd.read_csv('results_multi/moon_limits.csv')
print('exclusions by n independently timed')
counts=[times.loc[(times.pid==r.pid)&(times.instr!=r.A)].shape[0] for r in lim.itertuples()]
print(pd.crosstab(pd.cut(counts,[-1,2,5,10,20,1e6]),lim.mass_excluded))
from exomoons.multi_replicate import signals
m={(x['pid'],x['instr']):x['moon'] for x in signals()}
for r in lim[lim.mass_excluded].itertuples():
    moon=m[r.pid,r.A]
    if r.M_fit_me/(1+moon['M_moon']/moon['M_planet'])<=r.M_lim_me:
        print("finite mass flip",r.pid,r.A)
# Check RSS identity using the full prediction covariance for two cases.
for pid,inst in [('GJ 9827 d','jwst'),('HIP 29442 d','cheops')]:
 t=times[times.pid==pid]
 u=t[t.instr!=inst]
 g=t[t.instr==inst]
 X=np.column_stack([np.ones(len(u)),u.n])
 A=np.column_stack([np.ones(len(g)),g.n])
 C=np.linalg.inv(X.T@(X/u.err_c.values[:,None]**2))
 r=g.tc.values-A@(C@(X.T@(u.tc.values/u.err_c.values**2)))
 S=np.diag(g.err_c.values**2)+A@C@A.T
 val=r@np.linalg.solve(S,r)
 print(pid,inst,'full covariance p',chi2.sf(val,len(r)))
 np.testing.assert_allclose(val,rss(t)-rss(u),rtol=1e-4)
