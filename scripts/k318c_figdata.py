"""Kepler-318 c: data for the deep-dive figures (results_kepler/k318c/).
  fold.csv       the transit folded on the linear ephemeris, binned to 10 min: the default detrending (biweight,
                 window 4 T14, transit masked) and the GP detrending (GP mean given the data minus the planet-only
                 model, GP form K318_GP2), with the default test's best-fit planet-only and planet+moon models.
  lc_stretch.csv 30 days of the raw light curve with the GP's mean, to show the star's variability.
  window_resid.csv  the per-epoch mean residual in the central +-0.11 d after each detrending (data minus the
                 planet-only model), real transits and pseudo-transits at P/2. Both detrendings leave the points
                 within T14/2 of the (pseudo-)transit centre out of the trend.
GP trend: the GP's mean given the data minus the planet-only model."""
import os
import sys
import warnings

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
warnings.filterwarnings("ignore")

if __name__ == "__main__":
    import pandoramoon as pandora
    import k318c_common as K
    from exomoons import search
    from exomoons import transit as tr
    from exomoons.config import RESULTS
    variant = os.environ.get("K318_GP2", "sho_q")
    c = K.context()
    p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
    t, f, e, cad, sec = lcd.time[keep], lcd.flux[keep], lcd.err[keep], lcd.cadence_s[keep], lcd.sector[keep]
    best = K.best_fit()
    fp_pl, _ = K.model_flux(best["planet"], t, cad, moon=False)
    _, ft_moon = K.model_flux(best["moon"], t, cad)
    # default detrending, exactly as the search
    priors, _, T0ref = search.planet_priors(p, g, t)
    lcp = pandora.prepare_lightcurve(t, f, t0=T0ref, period=g["P"], duration=g["T14"], priors=priors,
                                     **search.prep_kw_for(p, g, priors))
    flat_bw = np.asarray(lcp["flat"])
    # GP detrending: the GP's mean given data / planet model
    near, reach = K.near_mask(t, g, p)
    gp = K.fit_gp(t, f, e, near, variant)
    # GP trend with the in-transit points (+-T14/2) left out, as the biweight's transit mask
    intr0 = np.abs(tr.phase(t, g["T0"], g["P"])) < 0.5 * g["T14"]
    mean, sd = gp.predict(t, f - fp_pl, e, mask=intr0)
    flat_gp = f - mean
    ph_h = 24 * tr.phase(t, g["T0"], g["P"])
    sel = np.abs(ph_h) < 12
    bins = np.arange(-12, 12.001, 1 / 6)
    idx = np.digitize(ph_h[sel], bins) - 1
    rows = []
    for b in range(len(bins) - 1):
        m = idx == b
        if m.sum() < 5:
            continue
        rows.append(dict(phase_h=0.5 * (bins[b] + bins[b + 1]), n=int(m.sum()),
                         bw=np.nanmean(flat_bw[sel][m]) - 1, gp=np.nanmean(flat_gp[sel][m]) - 1,
                         bw_err=np.nanstd(flat_bw[sel][m]) / np.sqrt(m.sum()),
                         gp_err=np.nanstd(flat_gp[sel][m]) / np.sqrt(m.sum()),
                         model_planet=np.mean(fp_pl[sel][m]) - 1, model_moon=np.mean(ft_moon[sel][m]) - 1))
    pd.DataFrame(rows).to_csv(RESULTS / "k318c" / "fold.csv", index=False)
    # 30 days of the raw light curve
    q = (t > t[0] + 200) & (t < t[0] + 230)
    pd.DataFrame(dict(t=t[q], flux=f[q] - 1, gp_mean=mean[q], in_window=near[q],
                      planet=fp_pl[q] - 1)).to_csv(RESULTS / "k318c" / "lc_stretch.csv", index=False)
    # per-epoch mean residual in the central +-0.11 d
    out = []
    for frac, kind in ((0.0, "transit"), (0.5, "pseudo")):
        ph = tr.phase(t, g["T0"] + frac * g["P"], g["P"])
        ep = np.round((t - g["T0"] - frac * g["P"]) / g["P"]).astype(int)
        cen = np.abs(ph) < 0.11
        if kind == "pseudo":
            # the default detrending for pseudo-transits: biweight with the pseudo-transit masked (1 T14)
            lcq = pandora.prepare_lightcurve(t, f, t0=T0ref + frac * g["P"], period=g["P"], duration=g["T14"],
                                             priors=priors, **search.prep_kw_for(p, g, priors))
            fb, model = np.asarray(lcq["flat"]), np.ones_like(t)
            mean_q, _ = gp.predict(t, f - 1, e, mask=near | (np.abs(ph) < 0.5 * g["T14"]))
            fg = f - mean_q
        else:
            fb, model, fg = flat_bw, fp_pl, flat_gp
        for n in np.unique(ep[cen]):
            s = cen & (ep == n)
            if s.sum() < 6:
                continue
            out.append(dict(kind=kind, epoch=int(n), n=int(s.sum()), bw=float(np.mean(fb[s] - model[s])),
                            gp=float(np.mean(fg[s] - model[s]))))
    pd.DataFrame(out).to_csv(RESULTS / "k318c" / "window_resid.csv", index=False)
    print(repr(gp), "done")
