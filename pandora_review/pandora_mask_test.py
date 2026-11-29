"""Does prepare_lightcurve's transit mask of exactly 1.0 x T14 (no margin) distort transits that arrive early or late
(TTVs) or are smeared by long cadences, and does that create moon evidence? Synthetic planet-only light curves with
stellar variability; the same data detrended with mask 1.0 and 1.5; detect() with default and massless-moon priors."""
import math
import warnings

import numpy as np

warnings.filterwarnings("ignore")
import pandoramoon as pandora  # noqa: E402
from pandoramoon.constants import G, M_JUP, M_SUN, R_SUN, DAY  # noqa: E402

P, k, b = 20.0, 0.1, 0.3
a = (G * (M_SUN + M_JUP) * (P * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3) / R_SUN
T14 = P / math.pi * math.asin(math.sqrt((1 + k) ** 2 - b ** 2) / a)


def lightcurve(ttv_min, cad_min, seed, n_tr=12, sig=250e-6):
    rng = np.random.default_rng(seed)
    cad = cad_min / 1440
    t = np.arange(-3.0, P * n_tr, cad)
    shifts = rng.normal(0, ttv_min, n_tr + 2) / 1440 if ttv_min > 0 else np.zeros(n_tr + 2)
    f = np.ones_like(t)
    k_ss = 5 if cad_min >= 10 else 1
    for e in range(-1, n_tr + 1):
        m = np.abs(t - e * P) < 1.0
        if not m.any():
            continue
        ts = t[m]
        if k_ss > 1:
            off = (np.arange(k_ss) + 0.5 - k_ss / 2) / k_ss * cad
            ts = (ts[:, None] + off[None, :]).ravel()
        _, _, fe = pandora.pandora_flux(0.4, 0.25, R_SUN, P, a, k, b, 0.0, 0.0, e * P + shifts[e + 1], 0.0, M_JUP,
                                        0.0, 1.0, 0.0, 0.0, 90.0, 0.0, 0.0, 0.0, P, k_ss, 0.0, 1.0,
                                        np.ascontiguousarray(ts))
        f[m] = np.asarray(fe)
    star = 1 + 1500e-6 * np.sin(2 * np.pi * t / 4.3) + 700e-6 * np.sin(2 * np.pi * t / 1.7 + 1.0)
    return t, f * star + sig * rng.standard_normal(t.size), cad


def run(t, f, cad, mask, massless):
    pri = pandora.default_priors(t0_bary=0.0, per_bary=P, r_planet=k, M_planet=M_JUP)
    if massless:
        pri = dict(pri, M_moon=pandora.Uniform(0, 1e-3 * pri["M_planet"].lo))
    lc = pandora.prepare_lightcurve(t, f, t0=0.0, period=P, duration=T14, mask=mask, priors=pri)
    tt, ff, ee = lc["time"], lc["flux"], lc["flux_err"]
    if cad * 1440 >= 10:
        off = (np.arange(5) + 0.5 - 2.5) / 5 * cad
        like = pandora.Likelihood((tt[:, None] + off[None, :]).ravel(), ff, ee, epoch_distance=P, supersampling_factor=5)
    else:
        like = pandora.Likelihood(tt, ff, ee, epoch_distance=P)
    ph = (lc["time_all"] - 0.0 + 0.5 * P) % P - 0.5 * P
    edge = (np.abs(ph) > 0.5 * T14) & (np.abs(ph) < 0.5 * T14 + 0.06)
    bump = 1e6 * np.nanmean(lc["flat"][edge] - 1)
    d = pandora.detect(like, pri, threads=1)
    return d["dlnz"], d["candidate"], bump


print(f"T14 = {24 * T14:.2f} h")
for label, ttv, cad in [("2-min, no TTV", 0, 2), ("2-min, TTV rms 20 min", 20, 2), ("30-min, no TTV", 0, 30),
                        ("30-min, TTV rms 20 min", 20, 30)]:
    for seed in [1, 2]:
        t, f, c = lightcurve(ttv, cad, seed)
        out = []
        for mask in [1.0, 1.5]:
            for massless in [False, True]:
                dl, cand, bump = run(t, f, c, mask, massless)
                out.append(f"mask {mask} {'massless' if massless else 'default '}: lnB {dl:+6.1f}{'*' if cand else ' '} "
                           f"edge {bump:+5.0f} ppm")
        print(f"{label:24s} seed {seed}: " + " | ".join(out), flush=True)
