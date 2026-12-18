#!/usr/bin/env python3
"""Independent circular-orbit, uniform-disc synthetic moons. No Pandora generation."""
import numpy as np
from exomoons import physics as h, gauntlet2 as g, vet,search
from unittest.mock import patch
from types import SimpleNamespace
import tempfile
from pathlib import Path
import pandas as pd
def area(d,r):
 d=np.maximum(abs(d),1e-12)
 c=lambda x:np.arccos(np.clip(x,-1,1))
 return (c((d*d+1-r*r)/(2*d))+r*r*c((d*d+r*r-1)/(2*d*r))-.5*np.sqrt(np.maximum(0,(1+r-d)*(1+r+d)*(d-1+r)*(d+1-r))))/np.pi
P=100
a=h.semi_major_axis(P,1)/h.R_SUN
ep=np.arange(8)
dt=np.arange(-.8,.8,1/720)
t=ep[:,None]*P+dt
for m,r,n in [(1,1,6),(4,2,6.001),(14,4,11.31)]:
 q=m*h.M_EARTH/h.M_JUP
 am=(h.G*(1+q)*h.M_JUP*(P*h.DAY/n)**2/(4*np.pi**2))**(1/3)/h.R_SUN
 x=a*np.sin(2*np.pi*t/P)
 dx=am*np.cos(2*np.pi*t*n/P+.5)
 xp=x-q/(1+q)*dx
 xm=x+dx/(1+q)
 # coplanar central transits. Handle nested bodies and omit partial mutual overlaps.
 k=r*h.R_EARTH/h.R_SUN
 dp,dm=area(xp,.1),area(xm,k)
 mask=(abs(dx)>.1+k)|(abs(dx)<.1-k)
 flux=1-dp-np.where(abs(dx)<.1-k,0,dm)
 base=1-area(x,.1)
 E=np.sum(mask*((flux-base)/.0005)**2,axis=1)
 for scale in [1,100]:
  e=E.copy(); e[1:]/=scale**2
  print(m,r,n,'error ratio',scale,'expected range',e.min(),e.max(),'rest',e.sum()-max(e),
        g.consistency_verdict(dict(cons_n_epochs=len(e),cons_exp_rest=e.sum()-max(e),cons_epochs=' '.join(f'{i}:{v:.2f}/{v:.2f}' for i,v in enumerate(e)))))
 print('rms shape change ppm',np.std(flux[:,mask.all(0)],axis=0).max()*1e6)
# Independent algebraic regression on depth order selection
for N in [20,80,160,320]:
 z=np.sort(np.random.default_rng(42).standard_normal((10000,N))+2)
 print('N',N,'false rate lower-half statistic',np.mean((z[:,N//2:].mean(1)/1.49-z[:,:N//2].mean(1)) /np.sqrt((1+1/1.49**2)*2/N)>5))
# Missing artifacts after overwrite
with tempfile.TemporaryDirectory() as d,patch.object(search,'OUT',Path(d)):
 search.save_products('a',{},[dict(epoch=5)],None,{})
 search.save_products('a',{},[],None,{})
 print('obsolete epochs',vet._transits('a').epoch.tolist())
# Independent replay of the current rule set
import json
for run in ('all2','kepler2'):
 root=Path('results_'+run+'_rerun')
 s=pd.read_csv(root/'search_results.csv',low_memory=False)
 c=pd.read_csv(root/'candidates.csv',low_memory=False)
 bad=s[s.g_success.eq(False)&s.status.eq('ok')]
 print(run,len(bad),'B measured',bad.dlnz.count(),'candidate rows',c.loc[c.pid.isin(bad.pid),['pid','survives']].to_dict('records'))
 print('missing only',c.loc[c['flags'].eq('transits missing or shallower than a moon allows at some covered epochs'),'pid'].tolist())
 print('ratio medians >.5',sum(s.moon_M_moon_over_M_planet_med>.5),'of',s.moon_M_moon_over_M_planet_med.count())
 print('dlnz within err',sum((s.dlnz-3).abs()<=s.dlnz_err))
 print('search skipped for room',s.moon_tests_skipped.notna().sum())
 print('seed disagreement',sum(c.cand_seed2.notna()&c.cand_seed3.notna()&c.cand_seed2.ne(c.cand_seed3)),sum(c.cand_seed2.notna()&c.cand_seed3.notna()))
for mission in ['tess','kepler']:
 d=pd.read_csv(f'results_corrected/{mission}/candidates_diagnostics.csv')
 d['hill_p']=(3*(1+d.mass_ratio)*(d.moon_per_d/d.period)**2)**(1/3)
 d['hill_pair']=(3*(d.moon_per_d/d.period)**2)**(1/3)
 print(mission,len(d),'changed proxy',sum((d.a_over_hill>.4895)!=(d.hill_p>.4895)))
 print(d.loc[(d.status=='survivor')|((d.a_over_hill>.4895)!=(d.hill_p>.4895)),['pid','status','a_over_hill','hill_p','hill_pair','mass_ratio','physical_why']].to_string(index=False))
