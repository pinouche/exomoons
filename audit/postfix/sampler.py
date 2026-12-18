"""Small integration test of the actual Pandora 2.1 sampler. No files written."""
from types import SimpleNamespace
import numpy as np
import pandoramoon as pm
from exomoons import depthfit, gauntlet2, search
from exomoons.pandora_adapter import detect, full_sampler

t = np.concatenate([np.linspace(tc-.3, tc+.3, 45) for tc in (5,15,25)])
f = 1 - .005 * (np.abs(search.tr.phase(t, 5., 10.)) < .1) + np.random.default_rng(42).normal(0,.001,len(t))
err = np.full_like(t,.001)
p = SimpleNamespace(rs=1., ms=1., mp_source="catalog(NEA)", mp_me=30.)
pr, _, _ = search.planet_priors(p, dict(P=10., T0=5., P_err=.0001, k=.07), t)
standard = pm.Likelihood(t, f, err, epoch_distance=10.)
assert full_sampler(standard, pr, threads=1).models["moon"].F_excluded > 0
cap = pm.Likelihood(t, f, err, epoch_distance=10.)
cap.rho_cap = gauntlet2.RHO_CAP
depth = depthfit.likelihood(t, f, err, 10., 1, (t//10).astype(int), dict.fromkeys(range(3), .05))
for label, like in zip(("regular","cap","depth"),(standard,cap,depth)):
    result = detect(like, pr)
    print(label, result["dlnz"], result["dlnz_err"], result["cap_ln_prior_mass"], flush=True)
    assert np.isfinite(result["dlnz"]) and result["dlnz_err"] > 0
    assert (result["cap_ln_prior_mass"] < 0) == (label == "cap")

from pandoramoon.gp import GP
gp = pm.Likelihood(t, f, err, epoch_distance=10., gp=GP(amp=.0001,tau=.3))
result = detect(gp, pr)
print("fixed GP",result["dlnz"],result["dlnz_err"])
assert np.isfinite(result["dlnz"]) and result["dlnz_err"] > 0
