#!/usr/bin/env python3
"""Saved cohort checks. Run .venv/bin/python -B audit/reproducers/legacy_archive.py"""
from astropy.io import fits
import numpy as np
import pandas as pd
for d in ['results_kepler2_rerun','results_all2_rerun','results_corot','results_jwst']:
 x=pd.read_csv(d+'/e2e_injections.csv')
 r=pd.read_csv(d+'/search_results_ranked.csv',low_memory=False).set_index('pid')
 c=pd.read_csv(d+'/candidates.csv')
 print(d,x.stage.value_counts().to_dict(),len(x),x.pid.nunique(),x.pid.map(r.n_channels).gt(0).sum(), x.pid.map(r.dil_applied).sum(),x.survives.sum())
 y=x[x.survives==True]
 print('already triggered', y.pid.map(r.n_channels).gt(0).sum(),'already survived',x.pid.isin(c.loc[c.survives,'pid']).sum())
 print(y.pid.value_counts().to_dict())
 if d=='results_corot':corot=r
for d in ['results_kepler2_rerun','results_all2_rerun']:
 for f in ['fpr_survivors_final','fpr_depth_matched','fpr_transit_matched']:
  try: a=pd.read_csv(d+'/'+f+'.csv')
  except FileNotFoundError:continue
  print(d,f,len(a),a.dlnz.notna().sum(),a.det_candidate.eq(True).sum())
obs=[]
for r in pd.read_csv("data/manifest_corot.csv").itertuples():
 with fits.open("data/"+r.path) as h:
  dt=np.diff(h[1].data['DATEHEL'])*86400
  obs.append(dict(tic=r.tic,v=h[0].header.get('N2_VER'),pipe=h[0].header.get('PIPE_VER'),
                  short=(abs(dt-32)<1).sum()>100,long=(abs(dt-512)<1).sum()>100))
o=pd.DataFrame(obs)
print(o.groupby(['v','pipe','short','long']).size())
mixed=o[o.short&o.long].tic
print(corot[corot.tic.isin(mixed)&corot.dlnz.notna()][['tic','n_channels','dlnz']])
