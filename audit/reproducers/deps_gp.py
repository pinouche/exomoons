#!/usr/bin/env python3
"""Known two-hyperparameter prior, equal probabilities. Unit baseline already removed."""
import numpy as np
from pandoramoon.gp import GP
t=np.linspace(-.2,.2,41)
err=np.full(len(t),.0002)
dip=-.0005*np.exp(-.5*(t/.03)**2)
def logLs(residual):
    return np.array([GP(a,.05).loglike_noise(t,1+residual,err) for a in [.00005,.0004]])
planet=logLs(dip)
moon=logLs(0*dip)
print('conditional',moon-planet,'marginal',np.logaddexp.reduce(moon)-np.logaddexp.reduce(planet))
