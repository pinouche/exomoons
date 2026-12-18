"""Numerical checks of contact prior normalization and exposure integration."""
import numpy as np
from scipy.stats import qmc
import pandoramoon as pm
from pandoramoon.sampling import _theta
from exomoons import transit as tr, pandora_adapter as adapter

t = np.linspace(-.11,.11,501)
like = pm.Likelihood(t,np.ones_like(t),np.full_like(t,.001),epoch_distance=10.)
priors = pm.default_priors(0.,10.,.1,M_planet=1e27)
priors["r_moon"] = pm.Uniform(0.,.07)
model = adapter._moon_model(like,priors)
draws = qmc.Sobol(model.ndim,scramble=True,seed=12).random_base2(16)
weights = np.array([np.exp(_theta(u,model.D)[1]) for u in draws])
total = weights.mean()+model.F_excluded
print("constant likelihood integrated mass",total,"contact mass",model.F_excluded)
assert abs(total-1) < .001

for c in [120,200,600,1765]:
    ts = t[:,None]+(np.arange(501)-250)*c/(501*86400)
    params = (0.,10.,.1,20.,.4,.4,.2)
    reference = tr.Model(ts.ravel(),np.ones(ts.size))(*params).reshape(ts.shape).mean(axis=1)
    estimate = tr.Model(t,np.full(t.size,c))(*params)
    print(c,"s max error ppm",np.max(abs(estimate-reference))*1e6)
