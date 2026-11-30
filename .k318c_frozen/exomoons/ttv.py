"""Transit timing, duration and depth variation statistics."""
import numpy as np
from scipy.stats import chi2 as chi2d


def linear_ephemeris(epochs, tc, sig):
    w = 1 / sig**2
    A = np.vstack([np.ones_like(epochs), epochs]).T
    cov = np.linalg.inv(A.T @ (A * w[:, None]))
    p = cov @ (A.T @ (w * tc))
    return p, cov, tc - A @ p


def _const_chi2(x, s):
    w = 1 / s**2
    xbar = np.sum(w * x) / np.sum(w)
    return float(np.sum(((x - xbar) / s) ** 2)), float(xbar)


def stats(rows, err_scale=1.0):
    """Chi-square tests against a linear ephemeris (TTV), a constant duration (TDV) and depth (TPV).

    rows: per-transit fit dicts with epoch, Tc, Tc_err, s, s_err, delta, delta_err (good transits only).
    err_scale: multiply all per-transit errors (population calibration).
    The 'jk' p-values drop the transit that contributes most, to test whether one transit drives the signal.
    """
    n = len(rows)
    if n < 3:
        return dict(n_good=n)
    ep = np.array([r["epoch"] for r in rows], float)
    tc = np.array([r["Tc"] for r in rows])
    stc = np.array([r["Tc_err"] for r in rows]) * err_scale
    s = np.array([r["s"] for r in rows])
    ss = np.array([r["s_err"] for r in rows]) * err_scale
    d = np.array([r["delta"] for r in rows])
    sd = np.array([r["delta_err"] for r in rows]) * err_scale
    (T0, P), cov, oc = linear_ephemeris(ep, tc, stc)
    c_ttv = float(np.sum((oc / stc) ** 2))
    c_tdv, sbar = _const_chi2(s, ss)
    c_tpv, dbar = _const_chi2(d, sd)
    out = dict(n_good=n, T0_lin=T0, P_lin=P, P_lin_err=float(np.sqrt(cov[1, 1])),
               chi2_ttv=c_ttv, p_ttv=float(chi2d.sf(c_ttv, n - 2)),
               chi2_tdv=c_tdv, p_tdv=float(chi2d.sf(c_tdv, n - 1)),
               chi2_tpv=c_tpv, p_tpv=float(chi2d.sf(c_tpv, n - 1)),
               oc_rms_min=float(1440 * np.std(oc)), tc_err_med_min=float(1440 * np.median(stc)),
               dur_scatter=float(np.std(s)), dur_err_med=float(np.median(ss)))
    if n >= 4:
        j = int(np.argmax((oc / stc) ** 2))
        keep = np.arange(n) != j
        _, _, oc2 = linear_ephemeris(ep[keep], tc[keep], stc[keep])
        out["p_ttv_jk"] = float(chi2d.sf(np.sum((oc2 / stc[keep]) ** 2), n - 3))
        j = int(np.argmax(((s - sbar) / ss) ** 2))
        keep = np.arange(n) != j
        out["p_tdv_jk"] = float(chi2d.sf(_const_chi2(s[keep], ss[keep])[0], n - 2))
    return out
