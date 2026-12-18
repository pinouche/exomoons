#!/usr/bin/env python3
from pathlib import Path
import pandas as pd,numpy as np,json
for root in map(Path,['results_all2_rerun','results_kepler2_rerun','results_jwst','results_corot']):
 d=pd.read_csv(root/'e2e_injections.csv')
 s=pd.read_csv(root/'search_results.csv',low_memory=False).set_index('pid')
 k=np.sqrt(d.moon_depth_ppm/1e6)
 weak=d.r_moon_re==1
 print(root,'1 Re total, below original floor',weak.sum(),(weak&(k<.1*d.pid.map(s.g_k))).sum())
 if 'record' in d:
  a=d.record.map(lambda r:json.loads(r).get('g_k',np.nan) if isinstance(r,str) else np.nan)
  print('1 Re with stored refit, below refit floor',sum(weak&a.notna()),sum(weak&(k<.1*a)))
  print(d.loc[weak&(k<.1*a),'pid'].value_counts().to_dict())
