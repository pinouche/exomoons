#!/usr/bin/env python3
from unittest.mock import patch
import tempfile
from pathlib import Path
import numpy as np
import pandas as pd
import pandoramoon as pm
from pandoramoon import search as s
from pandoramoon.constants import M_JUP
from astropy.io import fits
from exomoons import lc,vet,gauntlet2 as g
like=pm.Likelihood(np.linspace(-.2,.2,21),np.ones(21),np.full(21,.001),epoch_distance=20.)
pri=pm.default_priors(0.,20.,.1,M_planet=M_JUP)
class Done(Exception):pass
for lo in [0,.01]:
 pri['per_moon']=pm.Uniform(lo,3.8)
 with patch.object(s.nss,'run') as run,patch.object(s,'_best_params',side_effect=Done):
  run.side_effect=lambda *a,**kw:dict(logz=0. if run.call_count==1 else -100.,dead_u=None,dead_L=None)
  try:s.detect(like,pri,threads=1)
  except Done:pass
  print('period floor, extra retries',lo,run.call_count-1-s.RECALL_PRESETS[.95]['repeats'])
with tempfile.TemporaryDirectory() as root:
 t=np.arange(130,dtype=float)*120/86400
 t[3]=t[4]; t[5]=np.nan
 e=np.ones(130);e[8]=0
 y=np.ones(130);y[3]=.99;y[6]=np.nan
 q=np.zeros(130,int);q[7]=32
 for rev in [False,True]:
  z=np.arange(len(t))
  if rev:z[[3,4]]=[4,3]
  columns=[fits.Column(name=name,array=arr[z],format=fmt) for name,arr,fmt in [('TIME',t,'D'),('PDCSAP_FLUX',y,'D'),('PDCSAP_FLUX_ERR',e,'D'),('QUALITY',q,'J')]]
  f=Path(root)/f'{rev}.fits'
  fits.BinTableHDU.from_columns(columns).writeto(f)
  l=lc.load(1,pd.DataFrame([dict(path=str(f),sector=1,tic=1,product='SPOC')]))
  print('reverse, kept, sorted, duplicate flux, dumps',rev,len(l),np.all(np.diff(l.time)>0),l.flux[l.time==t[4]],len(l.dump_times))
for x in [2.999999,3.,3.000001]:
 print(x,g.sig_pandora_v2(dict(status='ok',dlnz=x)),g._rerun_flag('aligned_s',dict(dlnz_aligned_s=x)),vet.part_rejects('drop1',dict(dlnz_drop1=x)))
for x in [4.99999,5.,5.00001]:
 print(x,vet.flags({'depth_missing_sigma':x},{}))
