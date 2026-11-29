"""Do Pandora's simultaneous-GP likelihoods remove the false moons that the default detrending leaves on variable
stars? Same synthetic planet-only light curves (2-min, variability 1500 + 700 ppm at 4.3 and 1.7 d)."""
import math
import time
import warnings
import numpy as np
warnings.filterwarnings("ignore")
import pandoramoon as pandora  # noqa: E402
from pandoramoon.gp import GP  # noqa: E402
from pandoramoon.constants import G, M_JUP, M_SUN, R_SUN, DAY  # noqa: E402
P, k, b = 20.0, 0.1, 0.3
a = (G * (M_SUN + M_JUP) * (P * DAY) ** 2 / (4 * math.pi ** 2)) ** (1 / 3) / R_SUN
T14 = P / math.pi * math.asin(math.sqrt((1 + k) ** 2 - b ** 2) / a)
cad = 2 / 1440
for seed in [1, 2, 3]:
    rng = np.random.default_rng(seed)
    t = np.arange(-3.0, P * 12, cad)
    star = 1 + 1500e-6 * np.sin(2 * np.pi * t / 4.3) + 700e-6 * np.sin(2 * np.pi * t / 1.7 + 1.0)
    _, _, fp = pandora.pandora_flux(0.4, 0.25, R_SUN, P, a, k, b, 0.0, 0.0, 0.0, 0.0, M_JUP, 0.0, 1.0, 0.0, 0.0, 90.0,
                                    0.0, 0.0, 0.0, P, 1, 0.0, 1.0, t)
    f = np.asarray(fp) * star + 250e-6 * rng.standard_normal(t.size)
    err = np.full(t.size, 250e-6)
    pri = pandora.default_priors(t0_bary=0.0, per_bary=P, r_planet=k, M_planet=M_JUP)
    reach = pandora.moon_reach(per_bary=P, priors=pri)
    ph = (t + 0.5 * P) % P - 0.5 * P
    win = np.abs(ph) < reach + 1.5 * T14            # fit windows; the GP is fitted outside them
    t0c = time.process_time()
    gp = GP.fit(t, f, err, mask=win)
    like = pandora.Likelihood(t, f, err, epoch_distance=P, gp=gp)
    d = pandora.detect(like, pri, threads=1)
    print(f"seed {seed}: GP amp {getattr(gp, 'amp', float('nan')):.2e} tau {getattr(gp, 'tau', float('nan')):.2f} d; "
          f"detect lnB {d['dlnz']:+.1f} candidate {d['candidate']}  ({time.process_time() - t0c:.0f} s CPU)", flush=True)
