#!/usr/bin/env python3
"""Read-only replay of archive with current code. Run from repository root."""
import json
import pandas as pd
import numpy as np
from exomoons.config import RESULTS as R
import gauntlet_v2_validate as V
import gauntlet_v2_score as S
import gauntlet_v2_ablation as A
from exomoons import gauntlet2 as g
print(R.name)
root=R/'v2'
rank=pd.read_csv(R/'search_results_ranked.csv', usecols=['pid','tic'])
h=V.holdout(root/'holdout',rank)
print('archived, evaluator',h['code_version'],V.code_version())
hosts=set(h['evaluated_hosts'])
print('overlap',hosts.intersection(V.development_hosts(rank)))
for f in R.glob('*inject*.csv'):
    d=pd.read_csv(f,low_memory=False)
    if 'pid' in d:
        print(f.name,len(set(rank[rank.pid.isin(d.pid)].tic)&hosts))
r=V.replay(root,rank)
assert all(set(f['training_hosts']).isdisjoint(f['evaluated_hosts']) for f in r['folds'])
print('P_epoch fold range', [f['calibration']['P_EPOCH_MIN'] for f in r['folds']])
for obj,path in [(r,'retention_replay.json'),(h,'holdout/retention.json')]:
    ar=json.loads((root/path).read_text())
    for k in ('gate','jackknife','per_statistic','differential_screen'):
        print(k,'matches',ar[k]==obj[k])
    print('N',obj['n_trials'],'A',[(k,v['kept'],v['total']) for k,v in obj['per_statistic'].items()])
    print('gate',obj['gate'],'jackknife',obj['jackknife']['kept'],'B',obj['differential_screen'])
p,plan=V.read_protocol(root/'holdout',rank)
d=plan.merge(pd.read_csv(root/'holdout/e2e_v2_detect.csv'),on=V.INJECTION_KEY)
a=V.stage_a(d,p)
b=V.stage_b(d,pd.read_csv(root/'holdout/e2e_v2.csv'),p)
print(a.groupby('pid').agg({'gate':['size',lambda x:x.eq('reject').sum()],'det_candidate':'sum'}))
print(b.groupby('tic')[['aligned_alone','kept']].sum())
print('all-success host loss upper endpoint',1-.025**(1/a.tic.nunique()))
det,counts,*_=S.score_injections(R)
print(counts.tail(1).to_string(index=False))
print(det.groupby('r_moon_re')[['stage_b_eligible','stage_b_missing','pass_v2']].sum())
ctl=pd.concat([pd.read_csv(f).assign(source=f.name) for f in root.glob('controls_*.csv')
               if not any(w in f.name for w in ['wrong','controls_moon_','_before_'])])
ctl=ctl[ctl.pid.isin(g.confirmed_pids())].copy()
print(ctl.groupby('source').agg({'pid':['size','nunique'],'record':'count'}))
print('duplicates',ctl.duplicated(['pid','mode','shift_d']).sum(),ctl.duplicated(['pid','mode','seed']).sum())
print('strong no record',len(ctl[ctl.record.isna()&ctl.dlnz.ge(3)]))
inj,det,cs,real=A.records(R)
for name,rows in [('moons',inj),('controls',cs),('real',real)]:
    vv=A.verdict_sets(rows,name!='real')
    print(name,len(rows),'v1/v2',sum(not o for o,n in vv),sum(not n for o,n in vv))
    for k in ('aligned_s','aligned','drop1','drop2'):
        print('missing',k,sum((not (n if k=='aligned_s' else o)) and not np.isfinite(g._num(m.get('dlnz_'+k))) for m,(o,n) in zip(rows,vv)))
    if name=='real':
        print([(m['pid'],o,n) for m,(o,n) in zip(rows,vv) if not o or not n])
    if name=='controls':
        print('passes by pid',pd.Series([m['pid'] for m,(o,n) in zip(rows,vv) if not n]).value_counts().to_dict())
        x=[m for m in rows if g._num(m.get('dlnz'))>=3 and isinstance(m.get('cons_epochs'),str)]
        print('gate',len(x),pd.DataFrame(map(A.gate_parts,x)).sum().to_dict())
        print('full replay',sum(not n for o,n in A.verdict_sets(rows,False)))
for name,rows in [('moons',inj),('controls',cs)]:
    vv=A.verdict_sets(rows,True)
    accepted=[m for m,(o,n) in zip(rows,vv) if not n]
    print(name,'missing required',sum(S.missing_v2_reruns(json.dumps(m)) for m in accepted))
    print('full rejections',S.table([n for o,n in A.verdict_sets(accepted,False)]).head().to_string(index=False))
    print('alone and any',sum(n==[V.ALIGNED_FLAG] for o,n in vv),sum(V.ALIGNED_FLAG in n for o,n in vv))
    if name=='controls':
        for f in sorted(set(m['_file'] for m in rows)):
            selected=[m for m in rows if m['_file']==f and g._num(m.get('dlnz'))>=3 and isinstance(m.get('cons_epochs'),str)]
            print(f,len(selected),sum(A.gate_parts(r)['epoch'] for r in selected))
print(ctl[ctl.record.isna()&ctl.dlnz.ge(3)][['pid','seed','dlnz','stage','why']])
for m,(o,n) in zip(real,A.verdict_sets(real,False)):
    if not n:
        print(m['pid'],m.get('sig_pandora_old'),g.sig_pandora_v2(m),m.get('pandora_cancelled'),{k:m.get('dlnz_'+k) for k in S.SHARED_RERUNS+['aligned_s']})
for name,rows in [('moons',inj),('controls',cs)]:
    print(name,'entire diff missing',[(m['pid'],m.get('_file')) for m,(o,n) in zip(rows,A.verdict_sets(rows,True)) if not n and S.missing_v2_reruns(json.dumps(m))])
for f in r['folds']:
    g.load_calibration(f['calibration'])
    print('fold rules', [m['pid'] for m,(o,n) in zip(real,A.verdict_sets(real,False)) if not n])
V.apply_protocol(p)
for m,(o,n) in zip(real,A.verdict_sets(real,False)):
    if not n and g.sig_pandora_v2(m):
        print('incomplete',m['pid'],g.flags_v2(dict(m,dlnz_aligned_s=None,error_aligned_s=None),require_complete=True)[0])
        print('low',g.flags_v2(dict(m,dlnz_aligned_s=2.99999),require_complete=True)[0])
        print('boundary',g.flags_v2(dict(m,dlnz_aligned_s=3),require_complete=True)[0])
        break
alt='kepler2_rerun' if R.name=='results_all2_rerun' else 'all2_rerun'
cal=json.loads((R.parent/f'results_{alt}/v2/calibration_v2.json').read_text())
g.load_calibration(dict(cal,E_MIN=-100,P_GROUP_MIN=2))
print('invalid values loaded',g.E_MIN,g.P_GROUP_MIN)
g.load_calibration(cal)
print('swapped gate rejects',sum(g.consistency_verdict(m)=='reject' for m in det))
V.apply_protocol(p)
print('actual gate rejects',sum(g.consistency_verdict(m)=='reject' for m in det))
for rows in [inj,cs]:
    print('survivors missing actual aligned_s',sum(not n and (g.sig_pandora_v2(m) or S.reference_channels(m)[0]) and not np.isfinite(g._num(m.get('dlnz_aligned_s'))) for m,(o,n) in zip(rows,A.verdict_sets(rows,True))))
from scipy.special import gammaincc
def epoch_reject(m):
    raw=[tuple(map(float,pair.split(':')[-1].split('/'))) for pair in m['cons_epochs'].split()]
    pairs=[(o,e) for o,e in raw if e>=0.1]
    q=sum((o-e)**2/(4*g.S2_EPOCH*e+(g.K_EPOCH*e)**2) for o,e in pairs)
    return bool(m['cons_exp_rest']>=9 and len(pairs)>=2 and gammaincc((len(pairs)-1)/2,q/2)<g.P_EPOCH_MIN)
print('direct control rejection',sum(map(epoch_reject,x)),len(x))
print('direct holdout rejection',sum(map(epoch_reject,a.to_dict('records'))))
print('paired placements',len(ctl),ctl.drop_duplicates(['pid','shift_d']).shape[0])
print('gate paired gains and losses',pd.crosstab(a.gate,a.det_candidate).to_dict())
print('missing Q',g.consistency_verdict(dict(cons_n_epochs=2,cons_dof_epoch=2,cons_exp_rest=10)))
from planet_only_fpr import placements
from unittest.mock import patch
job=placements({'mock':10},1,7)[0]
done={(job[0],job[2])}  # constant mode
print('different-mode jobs left',[(pid,seed) for pid,shift,seed in placements({'mock':10},1,7)
                                    if (pid,seed) not in done])
with patch.object(V,'code_version',return_value='new evaluator'):
    print('different evaluator accepted',V.holdout(root/'holdout',rank)['code_version'])
