"""Kepler-318 c: is the simultaneous-GP rerun (which drops ln B from 398 to 4.2) a well-specified noise model?

For each GP form in k318c_common.VARIANTS, on the real light curve (the transit and moon windows left out of the
hyperparameter fit, as vet._gp_detect):
  - the fitted hyperparameters and the maximised log likelihood (nll, BIC) on the same data;
  - a predictive check where it matters: pseudo-transit windows of the same width at three other phases
    (P/4, P/2, 3P/4), each left out and predicted by the GP from the rest; the mean residual over the central
    +-0.11 d (where the claimed moon dip lies) divided by its predicted sd gives z, which is N(0, 1) if the GP's
    uncertainty across a masked window is right (sd(z) > 1: GP too confident, < 1: too loose, i.e. it could
    absorb dips);
  - the same check for the default detrending (biweight, window 4 T14, the window masked);
  - Pandora's planet+moon vs planet-only test with this GP (ln B on the real transits).
Usage: k318c_gp_audit.py WORKERS [VARIANT ...]  -> results_kepler/k318c/gp_audit.csv"""
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
import multiprocessing as mp

import numpy as np
import pandas as pd

sys.path.insert(0, __import__("os").path.dirname(__import__("os").path.abspath(__file__)))
warnings.filterwarnings("ignore")


def predictive_check(gp, t, f, e, near, g, half, centre=0.11, outliers=None, tag="pc"):
    """z of the mean residual over the central +-centre d of masked pseudo-transit windows (see module doc)."""
    from exomoons import transit as tr
    y = f - 1.0
    if outliers is not None:
        y = np.where(outliers, np.nan, y)
    zs, amps, sds = [], [], []
    for frac in (0.25, 0.5, 0.75):
        ph = tr.phase(t, g["T0"] + frac * g["P"], g["P"])
        pseudo = np.abs(ph) < half
        m = near | pseudo | ~np.isfinite(y)
        mean, sd = gp.predict(t, np.where(np.isfinite(y), y, 0.0), e, mask=m)
        ep = np.round((t - g["T0"] - frac * g["P"]) / g["P"]).astype(int)
        cen = (np.abs(ph) < centre) & np.isfinite(y) & ~near
        for n in np.unique(ep[cen]):
            s = cen & (ep == n)
            if s.sum() < 6:
                continue
            r = float(np.mean(y[s] - mean[s]))
            v = float(np.mean(sd[s] ** 2)) + float(np.mean((gp.err_scale * e[s]) ** 2)) / s.sum()
            zs.append(r / np.sqrt(v))
            amps.append(r)
            sds.append(np.sqrt(v))
    zs = np.array(zs)
    mad = 1.4826 * np.median(np.abs(zs - np.median(zs)))
    d = dict(n=len(zs), sd_z=float(np.std(zs)), mad_z=float(mad), frac_abs_z_gt3=float(np.mean(np.abs(zs) > 3)),
             rms_resid_ppm=1e6 * float(np.std(amps)), med_pred_sd_ppm=1e6 * float(np.median(sds)))
    return {f"{tag}_{k}": v for k, v in d.items()}


def biweight_check(t, f, near, g, half, window, centre=0.11, sector=None, tag="bw"):
    """The default detrending's residual over the same pseudo windows (biweight, window 4 T14, the window masked):
    the mean over the central +-centre d, and its rms over the pseudo windows."""
    from wotan import flatten
    from exomoons import transit as tr
    out = []
    for frac in (0.25, 0.5, 0.75):
        ph = tr.phase(t, g["T0"] + frac * g["P"], g["P"])
        pseudo = np.abs(ph) < half
        m = near | pseudo
        trend_flat = np.full(len(t), np.nan)
        for s in np.unique(sector):
            q = sector == s
            u = q & ~m
            if u.sum() < 50:
                continue
            _, trd = flatten(t[u], f[u], method="biweight", window_length=window, return_trend=True)
            ok = np.isfinite(trd)
            trend_flat[q] = np.interp(t[q], t[u][ok], trd[ok])
        ep = np.round((t - g["T0"] - frac * g["P"]) / g["P"]).astype(int)
        cen = (np.abs(ph) < centre) & ~near
        for n in np.unique(ep[cen]):
            s = cen & (ep == n) & np.isfinite(trend_flat)
            if s.sum() < 6:
                continue
            out.append(float(np.mean(f[s] / trend_flat[s] - 1.0)))
    out = np.array(out)
    d = dict(n=len(out), rms_resid_ppm=1e6 * float(np.std(out)), mean_resid_ppm=1e6 * float(np.mean(out)),
             frac_below_m300ppm=float(np.mean(out < -3e-4)))
    return {f"{tag}_{k}": v for k, v in d.items()}


def job(variant):
    import k318c_common as K
    t0 = time.time()
    out = dict(variant=variant)
    try:
        c = K.context()
        p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
        t, f, e = lcd.time[keep], lcd.flux[keep], lcd.err[keep]
        near, reach = K.near_mask(t, g, p)
        half = reach + 1.5 * g["T14"]
        gp = K.fit_gp(t, f, e, near, variant)
        out["fit_s"] = time.time() - t0
        outl = getattr(gp, "outliers", None)
        # the noise model's log likelihood on the same points (outside the windows; outliers kept, so that all
        # variants are scored on the same data)
        out["loglike_oot"] = float(gp.loglike_noise(t, f, e, mask=near))
        out["n_oot"] = int((~near).sum())
        out.update(gp=repr(gp), err_scale=gp.err_scale, amp_ppm=1e6 * gp.amp if gp.amp else np.nan,
                   tau_d=gp.tau if gp.tau else np.nan, Q=gp.Q if gp.Q else np.nan,
                   n_outliers=int(outl.sum()) if outl is not None else 0,
                   n_steps=int(len(getattr(gp, "steps", []))))
        # window-wide mask (+-reach+1.5 T14, centre +-0.11 d) and transit-only mask (+-T14/2, centre +-T14/2)
        out.update(predictive_check(gp, t, f, e, near, g, half, outliers=outl, tag="pcwin"))
        out.update(predictive_check(gp, t, f, e, near, g, 0.5 * g["T14"], centre=0.5 * g["T14"], outliers=outl,
                                    tag="pctr"))
        if variant == "sho":
            out.update(biweight_check(t, f, near, g, half, 4 * g["T14"], sector=lcd.sector[keep], tag="bwwin"))
            out.update(biweight_check(t, f, near, g, 0.5 * g["T14"], 4 * g["T14"], centre=0.5 * g["T14"],
                                      sector=lcd.sector[keep], tag="bwtr"))
        out.update({f"det_{k}": v for k, v in K.gp_detect_with(c, variant, gp=gp).items() if k not in ("variant", "gp")})
    except Exception as ex:  # noqa: BLE001
        import traceback
        out["error"] = f"{type(ex).__name__}: {ex}"
        traceback.print_exc()
    out["minutes"] = (time.time() - t0) / 60
    print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in out.items()}, flush=True)
    return out


if __name__ == "__main__":
    import k318c_common as K
    from exomoons.config import RESULTS
    workers = int(sys.argv[1])
    variants = sys.argv[2:] or list(K.VARIANTS)
    path = RESULTS / "k318c" / "gp_audit.csv"
    old = pd.read_csv(path) if path.exists() else pd.DataFrame()
    rows = []
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, v) for v in variants]
        for fut in as_completed(futs):
            rows.append(fut.result())
            new = pd.DataFrame(rows)
            keep_old = old[~old.variant.isin(new.variant)] if len(old) else old
            pd.concat([keep_old, new], ignore_index=True).to_csv(path, index=False)
