"""Kepler-318 c: is the broad dip beside the transit (default detrending: ~-130 ppm at 2-4 h from mid-transit) in the
raw light curve? No detrending of the whole light curve: per epoch, a polynomial in time is fitted to the raw flux
5-15 h from the (pseudo-)transit centre only and divided out; the epochs are stacked. The same at 60 pseudo-transit
phases (1.0-10.8 d from the transit) gives the null distribution of the stacked levels.
-> results_kepler/k318c/raw_stack.csv (profiles), raw_stack_levels.csv (levels per phase and baseline degree)"""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")

INNER, OUTER = 5.0, 15.0  # baseline fit range [h]
WING = (1.8, 4.0)         # wing region [h] (beyond the smeared transit, inside the moon-model dip)
CORE = 1.2                # core region [h]


def stack(t, f, e, centre0, P, deg, model=None):
    dt_all = 24 * (((t - centre0) + 0.5 * P) % P - 0.5 * P)
    ep = np.round((t - centre0) / P).astype(int)
    res, dts, ws = [], [], []
    for n in np.unique(ep[np.abs(dt_all) < OUTER]):
        s = (ep == n) & (np.abs(dt_all) < OUTER)
        dt = dt_all[s]
        base = (np.abs(dt) > INNER)
        if (base & (dt < 0)).sum() < 8 or (base & (dt > 0)).sum() < 8 or (np.abs(dt) < 2).sum() < 4:
            continue
        y = f[s] / (model[s] if model is not None else 1.0)
        c = np.polyfit(dt[base], y[base], deg)
        r = y / np.polyval(c, dt) - 1
        res.append(r[~base]), dts.append(dt[~base])
    if not res:
        return None
    return np.concatenate(dts), np.concatenate(res), len(res)


def levels(dt, r):
    w = (np.abs(dt) > WING[0]) & (np.abs(dt) < WING[1])
    return dict(wing=float(np.mean(r[w])), wing_lead=float(np.mean(r[w & (dt < 0)])),
                wing_trail=float(np.mean(r[w & (dt > 0)])), core=float(np.mean(r[np.abs(dt) < CORE])))


if __name__ == "__main__":
    import k318c_common as K
    from exomoons.config import RESULTS
    c = K.context()
    g, lcd, keep = c["g"], c["lcd"], c["keep"]
    t, f, e, cad = lcd.time[keep], lcd.flux[keep], lcd.err[keep], lcd.cadence_s[keep]
    best = K.best_fit()
    fp_g = None
    rows, prof = [], []
    offsets = [0.0] + list(np.linspace(1.0, 10.8, 60))
    for deg in (1, 2, 3):
        for off in offsets:
            out = stack(t, f, e, g["T0"] + off, g["P"], deg)
            if out is None:
                continue
            dt, r, n = out
            d = dict(deg=deg, offset_d=off, n_epochs=n, **levels(dt, r))
            if off == 0.0:
                # the real transits: levels after dividing by each model (planet-only best fit, planet+moon)
                for name, par, moon in (("planet", best["planet"], False), ("moon", best["moon"], True)):
                    fp, ft = K.model_flux(par, t, cad, moon=moon)
                    o2 = stack(t, f, e, g["T0"], g["P"], deg, model=ft)
                    d.update({f"{k}_minus_{name}": v for k, v in levels(o2[0], o2[1]).items()})
                bins = np.arange(-5, 5.001, 0.5)
                ix = np.digitize(dt, bins) - 1
                for b in range(len(bins) - 1):
                    m = ix == b
                    prof.append(dict(deg=deg, phase_h=0.5 * (bins[b] + bins[b + 1]), flux=float(np.mean(r[m])),
                                     err=float(np.std(r[m]) / np.sqrt(m.sum())), n=int(m.sum())))
            rows.append(d)
    L = pd.DataFrame(rows)
    L.to_csv(RESULTS / "k318c" / "raw_stack_levels.csv", index=False)
    pd.DataFrame(prof).to_csv(RESULTS / "k318c" / "raw_stack.csv", index=False)
    for deg, s in L.groupby("deg"):
        real, null = s[s.offset_d == 0].iloc[0], s[s.offset_d > 0]
        z = (real.wing - null.wing.mean()) / null.wing.std()
        print(f"deg {deg}: real wing {1e6 * real.wing:.0f} ppm (lead {1e6 * real.wing_lead:.0f}, trail "
              f"{1e6 * real.wing_trail:.0f}); pseudo wings {1e6 * null.wing.mean():.0f} +- {1e6 * null.wing.std():.0f} ppm"
              f" (z {z:.1f}; {int((null.wing <= real.wing).sum())} of {len(null)} as low); core {1e6 * real.core:.0f}; "
              f"after planet-only model: wing {1e6 * real.wing_minus_planet:.0f}, core {1e6 * real.core_minus_planet:.0f};"
              f" after planet+moon: wing {1e6 * real.wing_minus_moon:.0f}, core {1e6 * real.core_minus_moon:.0f}")
