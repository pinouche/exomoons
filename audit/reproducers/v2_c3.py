#!/usr/bin/env python3
"""Read-only frozen calibration replay. See V2.md."""
import os
from pathlib import Path
import pandas as pd
import numpy as np
import sys
R=Path('results_corrected').resolve()
os.environ.update(EXOMOONS_ROOT=str(R.parent),EXOMOONS_RUN='all2_rerun',EXOMOONS_RULES=str(R/'rules_frozen.json'),EXOMOONS_GAUNTLET='v1')
sys.path[:0]=[str(R/'code/src'),str(R/'code/scripts')]
import c3_rule_decision as rd
for m in ['kepler','tess']:
    d=pd.read_csv(R/m/'recovery_test.csv')
    b=pd.read_csv(R/m/'cases/inj_test_results.csv')
    p=pd.read_csv(R/m/'cases/inj_test.csv')
    assert set(p.case_id)==set(b.case_id)
    j=d.merge(b[['case_id','dlnz']],on='case_id',validate='one_to_one')
    print(m,len(d),d.kept.sum(), len(j), 'changed lnB',(~np.isclose(j.dlnz_x,j.dlnz_y,equal_nan=True)).sum(),
          'crossings', (j.dlnz_x.ge(3)!=j.dlnz_y.ge(3)).sum())
    print(j[(j.dlnz_x.ge(3)!=j.dlnz_y.ge(3))][['case_id','dlnz_x','dlnz_y','status']].head())
    print('one earth',d.loc[d.r_moon_re==1].groupby('tic').kept.sum())
orig=rd.mission_inputs
def all_rows(m):
    d,c=orig(m)
    d['record_source']='all'
    return d,c
for method in [orig,all_rows]:
    rd.mission_inputs=method
    data,cal,meta=rd.scored()
    for m,(d,c,split) in data.items():
        a=d[d.split.eq('CAL') & ~d.mass_prior_affected]
        z=c[~c.mass_prior_affected]
        print(m,meta[m+'_meta']['n_lnB3'], cal[m]['P_EPOCH_MIN'])
        print('moons',[(a['v_'+k].eq('survivor').sum(),a['v_'+k].eq('unresolved').sum()) for k in rd.CONFIGS])
        print('controls',[(z['v_'+k].eq('survivor').sum(),z['v_'+k].eq('unresolved').sum()) for k in rd.CONFIGS])
        print('paired bounds',rd.paired(z,'v1','v2dec')[:2])
import json
from exomoons import gauntlet2 as g
for m in ['kepler','tess']:
    d=pd.read_csv(R/m/'cases/inj_test_results.csv')
    records=[json.loads(r.record) for r in d.itertuples() if isinstance(r.record,str)]
    g.set_decisions(dict(z=False,group=False,epoch=True))
    def gates(vals):
        g.load_calibration(vals)
        return np.array([g.consistency_verdict(r) for r in records])
    before=gates(json.loads((R/'rules_frozen.json').read_text())['rules']['calibration'][m])
    after=gates(cal[m])
    print(m,'changed',sum(before!=after),'rejects',sum(before=='reject'),sum(after=='reject'))
    t,c,_=data[m]
    print('overlap control TEST',set(t[t.split=='TEST'].tic)&set(c.tic))
