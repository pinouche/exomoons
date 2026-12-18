"""Small planet-only smoke test. Synthetic batman observations, Pandora recovery."""
import numpy as np
from types import SimpleNamespace
from exomoons import search, transit as tr
from exomoons.physics import semi_major_axis, R_SUN
p = SimpleNamespace(rs=1., ms=1., mp_source="catalog(NEA)", mp_me=100.)
t = np.arange(0.,30.,200./86400)
cad = np.full_like(t,200.)
a = semi_major_axis(10.,1.)/R_SUN
obs = tr.Model(t,cad)(5.,10.,.07,a,.3,.4,.2)
err = np.full_like(t,.0007)
obs += np.random.default_rng(42).standard_normal(len(t))*err
near = np.abs(tr.phase(t,5.,10.))<.35
g = tr.fit_global(t[near],obs[near],err[near],cad[near],5.,10.,.07,.17,(.4,.2))
assert g and g["success"]
lcd = SimpleNamespace(time=t,flux=obs,cadence_s=cad,sector=np.ones(len(t),int))
out, rows, _, _ = search.analyse_planet(p,g,lcd,np.ones(len(t),bool),[])
print({k:out.get(k) for k in ("status","n_good","dlnz","dlnz_err","prior_r_moon_lo","det_skipped","cons_n_epochs","cons_error")})
assert out["status"]=="ok" and np.isfinite(out["dlnz"]) and len(rows)==3
if search.GAUNTLET=="v2":
    assert out["cons_n_epochs"]==3
