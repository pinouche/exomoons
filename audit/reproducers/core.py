#!/usr/bin/env python3
"""Read only. Run at repo root with the reference TESS environment."""
import json
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.stats import chi2
from scipy.integrate import quad
from unittest.mock import patch
from exomoons import vet, gauntlet2 as g, transit as tr, depthfit, ttv, search, ose
from types import SimpleNamespace
rng=np.random.default_rng(411)
# Fixed planet and moon, then fit a common amplitude on the tested observations.
n=100000
x=rng.normal(size=(n,6))
for z in [x, x-x.mean(1,keepdims=True), (.5**.5)*(x+rng.normal(size=(n,1)))]:
 print('Q mean, > chi2(5) 99%',np.mean((z*z).sum(1)),np.mean((z*z).sum(1)>chi2.isf(.01,5)))
print('rest z mean fixed, selected',((x.sum(1)-x.max(1))/np.sqrt(5)).mean(),
 ((x.sum(1)-x.max(1))/np.sqrt(5))[x.sum(1)>2*np.sqrt(6)].mean())
# Actual depth-check decision with well covered, constant, weak planetary transits.
for sn in [2,3,5]:
 vals=[]
 for _ in range(100):
  d=pd.DataFrame(dict(depth=rng.normal(sn,1,160)*1e-4,depth_err=1e-4,epoch=np.arange(160),sector=1))
  with patch.object(vet,'epoch_depths',return_value=d):
   vals.append(vet.depth_check({})['depth_missing_sigma'])
 print('missing',sn,np.median(vals),sum(np.array(vals)>5))
print('missing reruns',g.flags_v2(dict(status='ok',dlnz=9,cons_n_epochs=3,cons_exp_rest=10),require_complete=True))
print('centroid no follow',vet.flags(dict(z_centr_col_wing=3.1),{}))
for e in [8.999,9.,9.001]:
 print('gate',e,g.consistency_verdict(dict(cons_n_epochs=2,cons_exp_rest=e,cons_epochs='0:99/99 1:9/9')))
print('rounding')
for o in [9.994,9.996]:
 s=f'0:{o:.2f}/200 1:10.00/10'
 print(s,g.noise_stats(dict(cons_epochs=s))['z_rest'])
# Transit-template errors, mask, mixed cadence, spots and planetary variability.
t=np.arange(-.33,.33,120/86400)
cad=np.full(t.size,120.)
T=tr.t14(10,.1,20,.4)
p=dict(T0=0.,P=10.,k=.1,aR=20.,b=.4,u1=.4,u2=.2,T14=T,depth=.01)
tmpl=tr.Template(p,[120.])
def curve(t):
 return tr.Model(t,np.full(t.size,120.))(0.,10.,.1,20.,.4,.4,.2)
y=curve(t)
for seconds in [120,200,600,1765]:
 grid=(np.arange(501)-250)/501
 exact=curve((t[:,None]+grid*seconds/86400).ravel()).reshape(-1,501).mean(1)
 k=5 if seconds>=600 else 1
 v=curve((t[:,None]+(np.arange(k)+.5-k/2)/k*seconds/86400).ravel()).reshape(-1,k).mean(1)
 est=tr.Model(t,np.full(t.size,seconds))(0.,10.,.1,20.,.4,.4,.2)
 print('max ppm batman global, search quadrature',seconds,1e6*max(abs(exact-est)),1e6*max(abs(exact-v)))
for name,f in dict(perfect=y,white=y+rng.normal(0,.0001,t.size),spot=y+.003*np.exp(-((t-.05)/.008)**2),
 variable=y+.001*np.cos(2*np.pi*t/.31),duration=curve(t/1.1),diluted=1+.8*(y-1),
 offset=curve(t-.02),outlier=y-.01*(np.arange(len(t))==200)).items():
 a=tr.fit_single(t,f,np.ones_like(t)*1e-4,cad,tmpl,0,.33,T/2)
 print(name,'minutes, stretch, depth',*(round(z,6) for z in [1440*a['Tc'],a['s'],a['delta']]))
print('duplicated partial coverage',tr.coverage(np.repeat(np.arange(-.05,0,.01),2),0,.1,.25,.01))
print('NaN flux, zero-weight outlier',ose.statistic(np.arange(3.),np.array([np.nan,0.,0.]),np.array([0.,1.,1.]),.2,[1]))
# The public ose.run filters nonfinite flat. Above probes statistic alone.
ep=np.array([0,1,2,5,7,8,11,14,17,19])
rows=[dict(epoch=i,Tc=10*i+.02*np.sin(2*np.pi*i/5),Tc_err=.0005*(1+i%3),s=1.,s_err=.01,delta=.01,delta_err=.001,good=True) for i in ep]
r=ttv.stats(rows)
fmap,info=g.shrunk_alignment(pd.DataFrame(rows),r,T)
print('planet TTV',r['p_ttv_jk'],info,max(abs(fmap([v['Tc'] for v in rows])-r['T0_lin']-ep*r['P_lin']))*1440)
# Mean proxy for projected displacement. Ratios in cycles per planet orbit.
for q,N,R in [(.001,6,1),(.01,6.001,2),(.05,11.31,4)]:
 frac=(3*(1+q)/N**2)**(1/3)
 ts=np.sin(2*np.pi*N*ep+1)
 print('q N Rearth hill_fraction displacement scatter in a_m',q,N,R,frac,ts.std())
# Exact depth integral against normalized Gaussian prior
v=quad(lambda a:np.exp(-.5*(13*a*a-25*a+((a-1)/.2)**2))/.2/np.sqrt(2*np.pi),-5,5)[0]
print('depth integral delta',depthfit._term(13.,25.,25.)+2*np.log(v))
for run in ['all2','kepler2']:
 root=Path('results_'+run+'_rerun')
 g.load_calibration(json.loads((root/'v2/calibration_v2.json').read_text()))
 g.set_decisions(json.loads((root/'v2/decisions_v2.json').read_text())['on'])
 df=pd.read_csv(root/'search_results.csv',low_memory=False)
 print(run,'unsuccessful but ok',df.loc[df.g_success.eq(False)&df.status.eq('ok'),'pid'].tolist()[:20], 'count',sum(df.g_success.eq(False)&df.status.eq('ok')))
 c=pd.read_csv(root/'candidates.csv',low_memory=False)
 for key in ['depth_missing_sigma','depth_step_sigma','depth_season_sigma','depth_trend_sigma']:
  bad=c[key]>5
  print(key,sum(bad),c.loc[bad&c.survives,'pid'].tolist())
 print('sole missing',c.loc[c['flags'].eq('transits missing or shallower than a moon allows at some covered epochs'),['pid','n_depth_epochs','g_snr']].head())
 for file in ['e2e_v2','real_records']:
  d=pd.read_csv(root/f'v2/{file}.csv')
  n=0; changed=[]; incomplete=[]
  for raw in d.record.dropna():
   r=json.loads(raw)
   fails=[k for k in [*vet.VARIANTS,'depth','gp'] if r.get('cand_'+k) is False and (r.get('dlnz_'+k) or 0)>3]
   if not fails:continue
   n+=1
   old=g.flags_v2(r,require_complete=True)[0]
   new=g.flags_v2({**r,**{'cand_'+k:True for k in fails}},require_complete=True)[0]
   if old and not new: changed.append((r["pid"],fails,[j for j in ("aligned_s","gp","seed2","seed3","w3","w6","depth","cosine","sap") if not np.isfinite(r.get("dlnz_"+j) or np.nan)]))
   if new and all('cancelled' in j for j in new):incomplete.append(r['pid'])
  print(file,len(d),'high B failed, changed, cancelled',n,len(changed),changed[:10],len(incomplete))
