#!/usr/bin/env python3
"""From root run .venv/bin/python -B audit/reproducers/legacy_resume.py"""
from pathlib import Path
import os,runpy,sys,json
from tempfile import TemporaryDirectory
from unittest.mock import patch
import pandas as pd
from exomoons import config,search,inject
sys.path.insert(0,str(Path("scripts").resolve()))
import kepler_end_to_end as e
import planet_only_fpr as f
with TemporaryDirectory() as td, patch.object(config,'RESULTS',Path(td)),patch.object(search,'OUT',Path(td)),patch.object(config,'GAUNTLET','v1'):
 p=Path(td)
 (p/'host').mkdir()
 (p/'host'/'summary.json').write_text(json.dumps({'row':dict(g_P=30,g_k=.1,rs=1,ms=1,mp_used_me=300)}))
 for file in ['e2e_targets.csv','search_results_ranked.csv']:
    pd.DataFrame([dict(pid='host')]).to_csv(p/file,index=False)
 keys=[dict(pid='host',seed=7000+i,r_moon_re=i+1.,a_frac=.25,rule_version='v1',stage='detection',why='no signal') for i in range(2)]
 pd.DataFrame(keys).to_csv(p/'e2e_injections.csv',index=False)
 pd.DataFrame(keys[:1]).to_csv(p/'plan.csv',index=False)
 with patch.dict(os.environ,E2E_PLAN=str(p/'plan.csv'),E2E_TAG=''):
    e.run(1)
 print('1 planned, saved',len(pd.read_csv(p/'e2e_injections.csv')))
 pid,shift,seed=f.placements({'host':30},1,7)[0]
 pd.DataFrame([dict(pid=pid,seed=seed,shift_d=shift,depth_matched=False,depth_test_mode='0',status='ok',dlnz=1,det_candidate=False)]).to_csv(p/'test.csv',index=False)
 with patch.dict(os.environ,FPR_RESUME='1',FPR_SEED='7',FPR_TRANSIT_MATCH='1',FPR_DEPTH_MATCH='0',FPR_DEPTH_TEST='0'),patch.object(sys,'argv',['planet_only_fpr.py','test.csv','1','1','host']):
    runpy.run_path('scripts/planet_only_fpr.py',run_name='__main__')
 print('transit_matched requested, recorded', 'transit_matched' in pd.read_csv(p/'test.csv'))
