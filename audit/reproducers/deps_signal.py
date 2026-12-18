#!/usr/bin/env python3
"""Pandora first-look on an independent batman planet with matched noise."""
import warnings
import numpy as np
import pandoramoon as pm
from pandoramoon.constants import G, M_JUP, M_SUN, R_SUN, DAY
from exomoons.transit import Model, t14
P, k, b = 20., .1, .3
a = (G*(M_SUN+M_JUP)*(P*DAY/(2*np.pi))**2)**(1/3)/R_SUN
duration = t14(P,k,a,b)
t = np.arange(-3.,12*P,2/1440)
planet = Model(t,np.full(t.size,120))(0.,P,k,a,b,.4,.25)
star = 1+.0015*np.sin(2*np.pi*t/4.3)+.0007*np.sin(2*np.pi*t/1.7+1)
pri = pm.default_priors(0.,P,k,M_planet=M_JUP)
for seed in range(1,4):
    noise = np.random.default_rng(seed).standard_normal(t.size)*.00025
    for case,y in [('white',planet+noise),('active',planet*star+noise),('oracle',(planet*star+noise)/star)]:
        with warnings.catch_warnings():
            warnings.simplefilter('ignore',UserWarning)
            lc = pm.prepare_lightcurve(t,y,0.,P,duration,priors=pri)
        like = pm.Likelihood(lc['time'],lc['flux'],lc['flux_err'],epoch_distance=P)
        r = pm.detect(like,pri,threads=1,seed=1)
        print(seed,case,lc['beta'],r['dlnz'],r['candidate'],r['dlnz_err'],np.ptp(r['logz_moon_runs']))
