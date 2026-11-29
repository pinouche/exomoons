"""Numerical checks of suspected issues in Pandora (pandoramoon) found while reading its source."""
import math
import warnings

import numpy as np

warnings.filterwarnings("ignore")
import pandoramoon as pandora  # noqa: E402
from pandoramoon.constants import G, M_EARTH, M_JUP, M_SUN, R_EARTH, R_SUN, DAY  # noqa: E402

print("=== 1. planet_mass_estimate: jump at 8 R_earth ===")
for R in [6, 7.9, 8.0, 10, 12, 14]:
    m = pandora.planet_mass_estimate(R * R_EARTH / R_SUN, R_SUN) / M_EARTH
    print(f"  R = {R:5.1f} R_earth -> M = {m:6.1f} M_earth")

print("\n=== 2. moon_reach in prepare_lightcurve ignores the stellar mass (uses M_sun) ===")
P = 100.0
pri = pandora.default_priors(t0_bary=0.0, per_bary=P, r_planet=0.1, R_star=R_SUN, M_star=M_SUN, M_planet=M_JUP)
r_sun = pandora.moon_reach(per_bary=P, priors=pri)                     # what prepare_lightcurve computes
for Ms in [1.0, 0.5, 0.3]:
    r_true = pandora.moon_reach(per_bary=P, priors=pri, M_star=Ms * M_SUN)
    print(f"  M_star = {Ms} M_sun: true reach {r_true:.3f} d, prepare_lightcurve's {r_sun:.3f} d "
          f"({100 * (r_true / r_sun - 1):+.0f} %)")

print("\n=== 3. moon prior: density implied by M_moon ~ U(0, 0.5 M_p) independent of r_moon ~ U(0.1, 0.7) r_p ===")
rng = np.random.default_rng(1)
for label, Mp, rp_re in [("Jupiter", M_JUP, 11.2), ("Neptune-size", 17 * M_EARTH, 3.9)]:
    rm = rng.uniform(0.1, 0.7, 200000) * rp_re * R_EARTH
    mm = rng.uniform(0, 0.5, 200000) * Mp
    rho = mm / (4 / 3 * math.pi * rm ** 3) / 1000  # g/cm^3
    print(f"  {label}: median moon density {np.median(rho):.0f} g/cm3; prior mass with rho > 20 g/cm3: "
          f"{np.mean(rho > 20):.0%}, > 100 g/cm3: {np.mean(rho > 100):.0%}")

print("\n=== 4. no Roche limit: share of the per_moon prior inside 2 planet radii (contact check only) ===")
for label, Mp, rp_re, Ms, P in [("Jupiter, P = 300 d", M_JUP, 11.2, M_SUN, 300.0), ("Neptune, P = 30 d", 17 * M_EARTH, 3.9, M_SUN, 30.0)]:
    pm = rng.uniform(0, 0.19 * P, 200000)
    a = (G * Mp * (pm * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3) / (rp_re * R_EARTH)
    print(f"  {label}: a_moon < 1.3 r_p (contact, excluded) {np.mean(a < 1.3):.1%}; 1.3-2.0 r_p (inside Roche, allowed) "
          f"{np.mean((a >= 1.3) & (a < 2.0)):.1%}; 2-3 r_p {np.mean((a >= 2) & (a < 3)):.1%}")

print("\n=== 5. b_bary prior U(0, 1): grazing planets cannot be fitted without a moon? ===")
def synth(b, k=0.12, P=10.0, n_tr=6, sig=300e-6, cad=2 / 1440, seed=3):
    t = np.concatenate([np.arange(-1.0, 1.0, cad) + P * e for e in range(n_tr)])
    a = (G * (M_SUN + M_JUP) * (P * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3) / R_SUN
    _, _, f = pandora.pandora_flux(0.4, 0.25, R_SUN, P, a, k, b, 0.0, 0.0, 0.0, 0.0, M_JUP, 0.0, 1.0, 0.0, 0.0, 90.0,
                                   0.0, 0.0, 0.0, P, 1, 0.0, 1.0, t)
    r = np.random.default_rng(seed)
    return t, np.asarray(f) + sig * r.standard_normal(t.size), sig
for b in [0.5, 0.95, 1.02]:
    t, f, sig = synth(b)
    like = pandora.Likelihood(t, f, np.full(t.size, sig), epoch_distance=10.0)
    depth = 1 - np.min(f)
    pri = pandora.default_priors(t0_bary=0.0, per_bary=10.0, r_planet=0.12, M_planet=M_JUP)
    d0 = pandora.detect(like, pri, threads=1)
    pri2 = dict(pri, b_bary=pandora.Uniform(0, 1.3))
    d1 = pandora.detect(like, pri2, threads=1)
    print(f"  b = {b}: planet only, no moon. detect ln B with b in [0, 1]: {d0['dlnz']:+.1f} (candidate {d0['candidate']}); "
          f"with b in [0, 1.3]: {d1['dlnz']:+.1f} (candidate {d1['candidate']})")
