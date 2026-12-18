"""Transit fitting: ephemeris refinement, global fit, and per-transit timing / duration / depth."""
import batman
import numpy as np
from scipy.optimize import least_squares

from .physics import q_to_u, u_to_q


def t14(P, k, aR, b):
    sin_i = np.sqrt(1 - np.clip(b / aR, 0, 1) ** 2)
    arg = np.sqrt(np.clip((1 + k) ** 2 - b**2, 0, None)) / (aR * sin_i)
    return P / np.pi * np.arcsin(np.clip(arg, 0, 1))


def t23(P, k, aR, b):
    sin_i = np.sqrt(1 - np.clip(b / aR, 0, 1) ** 2)
    arg = np.sqrt(np.clip((1 - k) ** 2 - b**2, 0, None)) / (aR * sin_i)
    return P / np.pi * np.arcsin(np.clip(arg, 0, 1))


def exposure_factor(cadence_s):
    """Midpoint grid with intervals at most 60 s. Pandora needs one factor per series."""
    return max(1, int(np.ceil(np.max(cadence_s) / 60)))


class Model:
    """batman light curve on a fixed time array with per-cadence exposure integration."""

    def __init__(self, t, cad_s):
        self.t = np.asarray(t, float)
        self.p = batman.TransitParams()
        self.p.t0, self.p.per, self.p.rp, self.p.a, self.p.inc = 0.0, 10.0, 0.1, 20.0, 90.0
        self.p.ecc, self.p.w, self.p.limb_dark, self.p.u = 0.0, 90.0, "quadratic", [0.4, 0.2]
        self.groups = []
        for c in np.unique(cad_s):
            m = cad_s == c
            # batman includes endpoints, so contract its integration span to the midpoint grid.
            n = exposure_factor(c)
            kw = dict(supersample_factor=n, exp_time=(1 - 1/n) * c / 86400) if n > 1 else {}
            self.groups.append((m, batman.TransitModel(self.p, self.t[m], **kw)))

    def __call__(self, T0, P, k, aR, b, u1, u2):
        p = self.p
        p.t0, p.per, p.rp, p.a = T0, P, k, aR
        p.inc = np.degrees(np.arccos(np.clip(b / aR, 0, 1)))
        p.u = [u1, u2]
        out = np.ones_like(self.t)
        for m, mod in self.groups:
            out[m] = mod.light_curve(p)
        return out


def phase(t, T0, P):
    return (t - T0 + 0.5 * P) % P - 0.5 * P


def box_search(t, flat, w, P0, Tref0, dur, half, P_err, span):
    """Locate the transits near the catalog ephemeris with a box of width 0.8 T14.

    Scans the reference time over Tref0 +- half and, if the catalog period is uncertain enough to
    smear the transits across our data span, a small grid of periods. Returns (Tref, P, snr).
    """
    n_ep = max(span / P0, 1.0)
    drift = 3 * n_ep * (P_err if np.isfinite(P_err) and P_err > 0 else 1e-4 * P0)
    if drift > dur / 4:
        half_range = drift / n_ep  # 3 sigma in period
        n = int(2 * half_range / (dur / (8 * n_ep))) + 1
        Ps = np.linspace(P0 - half_range, P0 + half_range, min(max(n, 3), 801))
    else:
        Ps = np.array([P0])
    if len(t) > 50_000:  # years of 2-min data: bin to T14/12 first (the box is 0.8 T14 wide)
        bw = dur / 12
        k = np.floor((t - t.min()) / bw).astype(np.int64)
        _, inv = np.unique(k, return_inverse=True)
        sw = np.bincount(inv, weights=w)
        t = np.bincount(inv, weights=w * t) / sw
        flat = np.bincount(inv, weights=w * flat) / sw
        w = sw
    dTs = np.arange(-half, half + dur / 20, dur / 20)
    best = (Tref0, P0, -np.inf)
    hb = 0.4 * dur
    for P in Ps:
        ph = phase(t, Tref0, P)
        o = np.argsort(ph)
        ph, y, ww = ph[o], (1 - flat[o]) * w[o], w[o]
        cy, cw = np.concatenate([[0], np.cumsum(y)]), np.concatenate([[0], np.cumsum(ww)])
        lo = np.searchsorted(ph, dTs - hb)
        hi = np.searchsorted(ph, dTs + hb)
        sw = cw[hi] - cw[lo]
        snr = np.where(sw > 0, (cy[hi] - cy[lo]) / np.sqrt(np.where(sw > 0, sw, 1)), -np.inf)
        j = int(np.argmax(snr))
        if snr[j] > best[2]:
            best = (Tref0 + dTs[j], P, float(snr[j]))
    return best


def fit_global(t, flat, err, cad_s, Tref, P, k0, dur0, u0, b0s=(0.3, 0.7)):
    """Least-squares fit of a limb-darkened transit (circular orbit) to detrended data near transit.

    Parameters: Tref, P, k = Rp/R*, log(a/R*), b in [0, 1], q1, q2 (weakly tied to the Teff-based prior).
    b <= 1 keeps the planet's centre on the stellar disc: an unconstrained b drifts to a flat no-transit
    model on poor starts, or to huge grazing bodies (k ~ 0.3, b ~ 1.3) that fit a moderate-SNR transit as
    well as a planet does. Two starting impact parameters; the better fit is kept.
    Returns a dict of best-fit values and 1-sigma errors, or None if the fit fails.
    """
    k0 = float(np.clip(k0, 0.005, 0.4))
    q10, q20 = u_to_q(*u0)
    model = Model(t, cad_s)
    lo = np.array([Tref - 0.5 * dur0, P * (1 - 1e-3), 1e-3, np.log(1.2), 0.0, 0.0, 0.0])
    hi = np.array([Tref + 0.5 * dur0, P * (1 + 1e-3), 0.6, np.log(1000), 1.0, 1.0, 1.0])

    def resid(x):
        T, Pp, k, laR, b, q1, q2 = x
        u1, u2 = q_to_u(q1, q2)
        m = model(T, Pp, k, np.exp(laR), b, u1, u2)
        return np.concatenate([(flat - m) / err, [(q1 - q10) / 0.1, (q2 - q20) / 0.1]])

    best = None
    for b0 in b0s:
        aR0 = float(np.clip(P / (np.pi * dur0) * np.sqrt(max((1 + k0) ** 2 - b0**2, 1e-3)), 1.5, 400))
        x0 = np.clip(np.array([Tref, P, k0, np.log(aR0), b0, q10, q20]), lo + 1e-9, hi - 1e-9)
        try:
            r = least_squares(resid, x0, bounds=(lo, hi), loss="soft_l1", f_scale=3.0,
                              x_scale=[dur0 / 10, P * 1e-5, k0 / 10, 0.05, 0.05, 0.05, 0.05], max_nfev=400)
        except (ValueError, np.linalg.LinAlgError):
            continue
        if not r.success or not np.isfinite(r.cost):
            continue
        if best is None or r.cost < best.cost:
            best = r
    if best is None:
        return None
    r = best
    T, Pp, k, laR, b, q1, q2 = r.x
    u1, u2 = q_to_u(q1, q2)
    aR = float(np.exp(laR))
    m = model(T, Pp, k, aR, b, u1, u2)
    chi2 = np.sum(((flat - m) / err) ** 2)
    dof = max(len(t) - 7, 1)
    J = r.jac
    try:
        cov = np.linalg.pinv(J.T @ J) * max(1.0, chi2 / dof)
        sig = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        sig = np.full(7, np.nan)
    dur = float(t14(Pp, k, aR, b))
    depth = float(1 - model(T, Pp, k, aR, b, u1, u2)[np.argmin(np.abs(phase(t, T, Pp)))]) if len(t) else np.nan
    intr = np.abs(phase(t, T, Pp)) < 0.5 * dur
    snr = float(np.sum((1 - m[intr]) * (1 - flat[intr]) / err[intr] ** 2) /
                np.sqrt(max(np.sum((1 - m[intr]) ** 2 / err[intr] ** 2), 1e-30))) if intr.any() else 0.0
    return dict(T0=float(T), T0_err=float(sig[0]), P=float(Pp), P_err=float(sig[1]), k=float(k),
                k_err=float(sig[2]), aR=aR, b=float(b), u1=float(u1), u2=float(u2), T14=dur,
                T23=float(t23(Pp, k, aR, b)), depth=depth, snr=snr, chi2_red=float(chi2 / dof),
                success=bool(r.success))


# ---------------------------------------------------------------------- per-transit fits

class Template:
    """Normalised transit shape g(dt) (1 at mid-transit, 0 outside) per cadence, from the global fit."""

    def __init__(self, g, cadences):
        self.T14 = g["T14"]
        self.dt = np.linspace(-0.8 * self.T14, 0.8 * self.T14, 4001)
        self.shape = {}
        for c in cadences:
            m = Model(self.dt + g["T0"], np.full(self.dt.size, c))
            f = m(g["T0"], g["P"], g["k"], g["aR"], g["b"], g["u1"], g["u2"])
            d0 = 1 - f.min()
            self.shape[c] = (1 - f) / d0 if d0 > 0 else np.zeros_like(f)
        self.depth0 = g["depth"]

    def __call__(self, x, cad):
        out = np.zeros_like(x)
        for c, shp in self.shape.items():
            m = cad == c
            out[m] = np.interp(x[m], self.dt, shp, left=0.0, right=0.0)
        return out


def _chi2_linear(dt0, y, w, G):
    """For each template row G[j]: weighted LS of y = c0 + c1 dt0 - delta G[j]; returns chi2 and delta."""
    n = G.shape[0]
    S0, S1, S2 = w.sum(), (w * dt0).sum(), (w * dt0**2).sum()
    Sg, Sgt, Sgg = G @ w, G @ (w * dt0), (G**2) @ w
    A = np.empty((n, 3, 3))
    A[:, 0, 0], A[:, 0, 1], A[:, 1, 0], A[:, 1, 1] = S0, S1, S1, S2
    A[:, 0, 2] = A[:, 2, 0] = -Sg
    A[:, 1, 2] = A[:, 2, 1] = -Sgt
    A[:, 2, 2] = Sgg + 1e-12 * S0  # tiny ridge: rows with no transit in the window stay solvable
    b = np.empty((n, 3))
    b[:, 0], b[:, 1], b[:, 2] = (w * y).sum(), (w * y * dt0).sum(), -(G @ (w * y))
    sol = np.linalg.solve(A, b[..., None])[..., 0]
    chi2 = (w * y * y).sum() - np.einsum("ij,ij->i", sol, b)
    # Refit the baseline at a depth boundary. For the rare case where
    # baseline constraints also bind, solve the full bounded problem.
    depth = sol[:, 2].clip(0, 1)
    bound = depth != sol[:, 2]
    if bound.any():
        baseline = np.linalg.solve(A[0, :2, :2], (b[bound, :2] - A[bound, :2, 2]*depth[bound, None]).T).T
        sol[bound, :2] = baseline
        residual = y - baseline[:, :1] - baseline[:, 1:] * dt0 + depth[bound, None]*G[bound]
        chi2[bound] = (residual**2) @ w
    for j in np.flatnonzero((abs(sol[:, 0]) > .5) | (abs(sol[:, 1]) > 1)):
        from scipy.optimize import lsq_linear
        design = np.column_stack((np.ones_like(dt0), dt0, -G[j]))
        fit = lsq_linear(design*np.sqrt(w[:, None]), y*np.sqrt(w), bounds=([-.5,-1,0],[.5,1,1]))
        chi2[j], depth[j] = (2*fit.cost, fit.x[2]) if fit.success else (np.inf, 0)
    return chi2, depth


def _profile_halfwidth(grid, chi2, best, delta_chi2):
    """Largest distance from the best fit to a grid point within delta_chi2 of the minimum.

    Equals sigma for a parabolic profile; reaches the far mode for a multi-modal one."""
    inside = grid[chi2 <= chi2.min() + delta_chi2]
    if inside.size < 2:
        return 0.0
    return float(max(inside.max() - best, best - inside.min()))


def fit_single(t, f, e, cad, tmpl, Tc0, half, tc_range):
    """Fit one transit: f = c0 + c1 (t - Tc0) - delta * g((t - Tc) / s).

    Coarse grid in (Tc, s) with the linear parameters solved exactly, then a least-squares refinement.
    Errors on Tc and s are the larger of the curvature (Jacobian) error and the half-width of the
    Delta-chi2 = max(1, chi2_red) region on a joint timing/stretch grid.
    This is an approximate interval for multi-modal timing likelihoods.
    """
    dt0 = t - Tc0
    y = f - 1
    w = 1 / e**2
    tcs = np.linspace(-tc_range, tc_range, 61)
    best = (np.inf, 0.0, 1.0, 0.0)
    for s in [0.7, 0.8, 0.9, 1.0, 1.1, 1.2, 1.35, 1.5]:
        G = np.stack([tmpl((dt0 - tc) / s, cad) for tc in tcs])
        chi2, dl = _chi2_linear(dt0, y, w, G)
        chi2 = np.where(dl > 0, chi2, np.inf)
        j = int(np.argmin(chi2))
        if chi2[j] < best[0]:
            best = (chi2[j], tcs[j], s, dl[j])
    if not np.isfinite(best[0]):
        return None
    _, tc, s, dl = best

    def resid(x):
        return (y - (x[3] + x[4] * dt0 - x[2] * tmpl((dt0 - x[0]) / x[1], cad))) / e

    lo = [-tc_range * 1.2, 0.4, 0.0, -0.5, -1.0]
    hi = [tc_range * 1.2, 2.5, 1.0, 0.5, 1.0]
    x0 = np.clip([tc, s, dl, 0.0, 0.0], np.array(lo) + 1e-9, np.array(hi) - 1e-9)
    try:
        r = least_squares(resid, x0, bounds=(lo, hi),
                          x_scale=[tmpl.T14 / 100, 0.02, max(dl, 1e-5) / 10, 1e-4, 1e-4], max_nfev=300)
    except ValueError:
        return None
    if not r.success or not np.isfinite(r.fun).all() or np.linalg.matrix_rank(r.jac) < 5:
        return None
    chi2 = float(np.sum(r.fun**2))
    dof = max(len(t) - 5, 1)
    scale = max(1.0, chi2 / dof)
    try:
        cov = np.linalg.pinv(r.jac.T @ r.jac) * scale
        sig = np.sqrt(np.clip(np.diag(cov), 0, None))
    except np.linalg.LinAlgError:
        return None
    tc_b, s_b = r.x[0], r.x[1]
    # Profile on a joint grid including the continuous solution. A narrow
    # off-grid secondary mode can still be missed. Batch by stretch.
    grid_tc = np.unique(np.r_[np.linspace(lo[0], hi[0], 121), tc_b])
    grid_s = np.unique(np.r_[np.linspace(lo[1], hi[1], 43), s_b])
    surface = []
    for stretch in grid_s:
        times = (dt0[None, :] - grid_tc[:, None]) / stretch
        shapes = tmpl(times, np.broadcast_to(cad, times.shape))
        value, _ = _chi2_linear(dt0, y, w, shapes)
        surface.append(value)
    surface = np.asarray(surface)
    if surface.min() < chi2 - scale:
        return None  # refinement converged on a materially worse local solution
    c_tc, c_s = surface.min(axis=0), surface.min(axis=1)
    tc_err = max(float(sig[0]), _profile_halfwidth(grid_tc, c_tc, tc_b, scale))
    s_err = max(float(sig[1]), _profile_halfwidth(grid_s, c_s, s_b, scale))
    return dict(Tc=Tc0 + tc_b, Tc_err=tc_err, Tc_err_curv=float(sig[0]), s=float(s_b), s_err=s_err,
                delta=float(r.x[2]), delta_err=float(sig[2]), chi2_red=chi2 / dof,
                at_edge=bool(abs(tc_b) > 0.98 * tc_range * 1.2 or s_b <= lo[1] + 1e-3 or s_b >= hi[1] - 1e-3))


def coverage(t, Tc, T14, half, cad_d):
    """Fractions of expected cadences present: in transit, first/last quarter, and baseline on each side."""
    def frac(a, b):
        n_exp = max((b - a) / cad_d, 1.0)
        return float(np.sum((t >= a) & (t < b)) / n_exp)
    h = 0.5 * T14
    return dict(cov_in=frac(Tc - h, Tc + h), cov_ing=frac(Tc - h, Tc - h / 2), cov_egr=frac(Tc + h / 2, Tc + h),
                cov_pre=frac(Tc - half, Tc - h), cov_post=frac(Tc + h, Tc + half))


MIN_PTS_TRANSIT = 8
# baseline of the per-transit windows on each side of the transit: max(T14, MIN_BASELINE_D) [d]; the JWST run sets 1 h
# (jwst.install: its visits are shorter than 0.2 d beside the transit)
MIN_BASELINE_D = 0.2


def fit_all_transits(t, f, e, cad, g, epochs, half):
    """Per-transit fits for the given epochs. Returns a list of dicts (one per epoch with data)."""
    tmpl = Template(g, np.unique(cad))
    out = []
    tc_range = min(0.5 * g["T14"], 0.25)
    for n in epochs:
        Tc0 = g["T0"] + n * g["P"]
        m = np.abs(t - Tc0) < half
        # at least MIN_PTS_TRANSIT points for the five-parameter fit; whether the transit is well covered is decided
        # by the coverage fractions below (a fixed 20 points, fine at TESS's 2-min cadence, excluded every transit
        # shorter than ~3.3 h at Kepler's 29.4-min cadence: 444 of 2,526 Kepler planets had no per-transit fit)
        if m.sum() < MIN_PTS_TRANSIT:
            continue
        cad_d = float(np.median(cad[m])) / 86400
        cv = coverage(t[m], Tc0, g["T14"], half, cad_d)
        res = fit_single(t[m], f[m], e[m], cad[m], tmpl, Tc0, half, tc_range)
        row = dict(epoch=int(n), Tc_pred=Tc0, npts=int(m.sum()), cadence_s=float(np.median(cad[m])), **cv)
        if res is not None:
            row.update(res)
        row["good"] = bool(res is not None and cv["cov_in"] > 0.7 and cv["cov_ing"] > 0.5 and
                           cv["cov_egr"] > 0.5 and cv["cov_pre"] > 0.4 and cv["cov_post"] > 0.4 and
                           not res["at_edge"] and res["delta"] > 5 * res["delta_err"] and
                           res["Tc_err"] > 0 and res["s_err"] > 0)
        out.append(row)
    return out
