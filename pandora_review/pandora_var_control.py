"""Control for the mask test: is the false moon evidence caused by stellar variability left over by the detrending?
Same planet-only light curves (2-min, no TTV): (a) white noise only, (b) variability removed with the true trend,
(c) variability detrended by prepare_lightcurve (biweight, window 4 T14, mask 1 T14), (d) as (c) with window 2 T14."""
import math
import warnings
import numpy as np
warnings.filterwarnings("ignore")
import pandoramoon as pandora  # noqa: E402
from pandoramoon.constants import G, M_JUP, M_SUN, R_SUN, DAY  # noqa: E402
P, k, b = 20.0, 0.1, 0.3
a = (G * (M_SUN + M_JUP) * (P * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3) / R_SUN
T14 = P / math.pi * math.asin(math.sqrt((1 + k) ** 2 - b ** 2) / a)
cad = 2 / 1440

def planet(t):
    _, _, f = pandora.pandora_flux(0.4, 0.25, R_SUN, P, a, k, b, 0.0, 0.0, 0.0, 0.0, M_JUP, 0.0, 1.0, 0.0, 0.0, 90.0,
                                   0.0, 0.0, 0.0, P, 1, 0.0, 1.0, t)
    return np.asarray(f)

def detect_on(t, f, window=None, sig=None):
    pri = pandora.default_priors(t0_bary=0.0, per_bary=P, r_planet=k, M_planet=M_JUP)
    lc = pandora.prepare_lightcurve(t, f, t0=0.0, period=P, duration=T14, window=window, priors=pri)
    err = lc["flux_err"] if sig is None else np.full(len(lc["time"]), sig)
    like = pandora.Likelihood(lc["time"], lc["flux"], err, epoch_distance=P)
    d = pandora.detect(like, pri, threads=1)
    return d["dlnz"], d["candidate"], lc["beta"]

for seed in [1, 2, 3]:
    rng = np.random.default_rng(seed)
    t = np.arange(-3.0, P * 12, cad)
    noise = 250e-6 * rng.standard_normal(t.size)
    star = 1 + 1500e-6 * np.sin(2 * np.pi * t / 4.3) + 700e-6 * np.sin(2 * np.pi * t / 1.7 + 1.0)
    fp = planet(t)
    res = []
    res.append(("white only", detect_on(t, fp + noise)))
    res.append(("true trend removed", detect_on(t, (fp * star + noise) / star)))
    res.append(("biweight w4", detect_on(t, fp * star + noise)))
    res.append(("biweight w2", detect_on(t, fp * star + noise, window=2.0)))
    print(f"seed {seed}: " + " | ".join(f"{n}: lnB {d:+6.1f}{'*' if c else ' '} beta {be:.2f}" for n, (d, c, be) in res), flush=True)
