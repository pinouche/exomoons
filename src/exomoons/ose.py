"""Stacking test for a moon's average dip around the planet's transits (orbital sampling effect).

A moon at projected distance a_s from its planet transits a time Delta = tau sin(theta) away from the
planet (tau = a_s / v_orb, theta its orbital phase). Averaged over many transits with random phases,
Delta follows the arcsine distribution on [-tau, tau], so the stacked moon signal at planet-centred
time x is depth * P(|x - Delta| <= T14 / 2): a shallow, symmetric 'wing' around the planet's transit
(Heller 2014; Teachey et al. 2018).

The statistic is the best signal-to-noise of that profile over a grid of tau, fitted with a free
baseline to the stacked flux outside the planet's transit. Its null distribution is measured on the
same light curve with the transit times shifted to stretches without transits (control stacks).
"""
import numpy as np


def arcsine_profile(x, tau, half_dur):
    def cdf(u):
        return 0.5 + np.arcsin(np.clip(u, -1, 1)) / np.pi
    return cdf((x + half_dur) / tau) - cdf((x - half_dur) / tau)


def statistic(x, r, w, half_dur, taus):
    """Max over tau of the SNR of a moon-wing dip; returns (snr, tau, amplitude, amplitude_err)."""
    Sw, Swr = w.sum(), (w * r).sum()
    best = (-np.inf, np.nan, np.nan, np.nan)
    for tau in taus:
        S = arcsine_profile(x, tau, half_dur)
        SwS, SwSS, SwSr = (w * S).sum(), (w * S * S).sum(), (w * S * r).sum()
        det = Sw * SwSS - SwS**2
        if det <= 0 or SwSS <= 0:
            continue
        A = (SwS * Swr - Sw * SwSr) / det
        sA = np.sqrt(Sw / det)
        if A / sA > best[0]:
            best = (float(A / sA), float(tau), float(A), float(sA))
    return best


def _gather(t, flat, w, centres, x_excl, x_max):
    xs, rs, ws = [], [], []
    x_excl = np.broadcast_to(x_excl, t.shape)
    for c in centres:
        lo, hi = np.searchsorted(t, [c - x_max, c + x_max])
        x = t[lo:hi] - c
        m = np.abs(x) > x_excl[lo:hi]
        xs.append(x[m])
        rs.append(flat[lo:hi][m] - 1)
        ws.append(w[lo:hi][m])
    if not xs:
        return np.array([]), np.array([]), np.array([])
    return np.concatenate(xs), np.concatenate(rs), np.concatenate(ws)


def run(t, flat, w, centres, P, T14, tau_min, tau_max, cadence_d, n_tau=16):
    """Stack around the given transit centres and against shifted control stacks.

    t must be sorted; flat is the detrended flux with other planets' transits removed; w the weights.
    Returns a dict with the statistic, the empirical false-alarm probability and a z-score relative to
    the controls, plus the binned stacked profile for plotting.
    """
    hd = 0.5 * T14
    taus = np.geomspace(tau_min, tau_max, n_tau)
    x_max = tau_max + hd + max(0.5 * T14, 0.1)
    ok = np.isfinite(flat) & (w > 0)
    x_excl = hd + 2 * np.broadcast_to(cadence_d, t.shape)[ok]
    t, flat, w = t[ok], flat[ok], w[ok]
    x, r, ww = _gather(t, flat, w, centres, x_excl, x_max)
    if len(x) < 50:
        return None
    snr, tau, A, sA = statistic(x, r, ww, hd, taus)
    if not np.isfinite(snr):
        return None
    wsum = ww.sum()
    # Control stacks: same epochs, centres shifted by 2 x_max ... P/2 in either direction
    shifts = np.arange(2 * x_max, 0.5 * P, 0.5 * x_max)
    shifts = np.concatenate([shifts, -shifts])
    ctrl = []
    for d in shifts:
        xc, rc, wc = _gather(t, flat, w, centres + d, x_excl, x_max)
        if len(xc) < 50 or wc.sum() < 0.5 * wsum:
            continue
        score = statistic(xc, rc, wc, hd, taus)[0]
        if np.isfinite(score):
            ctrl.append(score)
    ctrl = np.array(ctrl)
    out = dict(ose_snr=snr, ose_tau=tau, ose_amp_ppm=1e6 * A, ose_amp_err_ppm=1e6 * sA,
               ose_n_ctrl=len(ctrl), ose_x_max=x_max)
    if len(ctrl) >= 5:
        out["ose_fap"] = float((1 + np.sum(ctrl >= snr)) / (1 + len(ctrl)))
        out["ose_z"] = float((snr - np.mean(ctrl)) / max(np.std(ctrl), 1e-9))
        out["ose_ctrl_mean"], out["ose_ctrl_std"] = float(np.mean(ctrl)), float(np.std(ctrl))
    # Binned stacked profile (including the transit itself) for plots
    xb, rb, wb = _gather(t, flat, w, centres, -1.0, x_max)
    edges = np.linspace(-x_max, x_max, 61)
    idx = np.digitize(xb, edges) - 1
    good = (idx >= 0) & (idx < 60)
    sw = np.bincount(idx[good], weights=wb[good], minlength=60)
    swr = np.bincount(idx[good], weights=(wb * rb)[good], minlength=60)
    with np.errstate(invalid="ignore", divide="ignore"):
        out["profile"] = dict(x=0.5 * (edges[1:] + edges[:-1]), r=swr / sw, err=1 / np.sqrt(sw))
    out["ctrl"] = ctrl
    return out
