"""Joint multi-instrument tests: transit timing across instruments, the combined moon-wing stack, and moon mass and
radius limits that come from different data (timing for the mass, photometry for the radius).

Timing. Every good transit time of every instrument (Kepler, K2, TESS, CoRoT, CHEOPS, JWST; ExoClock's ground-based
and literature times) on one linear ephemeris. Each instrument's timing errors are first calibrated on control
planets (single-planet systems without reported TTVs, >= 2 instruments): the scale is the robust spread of the
normalised residuals, and the instrument's mean offset is checked there too (a clock or time-system error). Per
planet: the joint chi2, every instrument's own chi2 and offset, and leave-one-instrument-out predictions (the
ephemeris from the other instruments, chi2 of this one's times about it). A timing signal counts as reproduced only
when at least two instruments show it on their own.

Stack. The moon-wing amplitude A(tau) +- sA(tau) of every instrument on the planet's common tau grid (Roche
distance to the Hill-stable limit), each error scaled by the spread of that instrument's control stacks; combined
by inverse variance, its maximum SNR over tau compared with combined control draws; the instruments' amplitudes at
the best tau tested for agreement (a moon's dip depth does not depend on the telescope).

Mass and radius. Extra independent Gaussian scatter limits give a circular random-phase
mass scale. For a fitted circular moon, bound its timing sinusoid at the actual epochs
after removing a linear ephemeris. Radius limits assume a common stack depth.

    python -m exomoons.multi_joint [timing|stack|limits|all]
"""
import json
import sys
import warnings

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import chi2 as chi2d

from . import multi, multi_lc, search
from .config import ROOT
from .physics import G, M_EARTH, M_SUN, R_EARTH, R_SUN, semi_major_axis

PROD = multi.OUT / "products"
LC_INSTR = ("kepler", "k2", "tess", "corot")
VISIT_INSTR = ("cheops", "jwst")
GROUND = ("exoclock", "literature")
ALL_INSTR = LC_INSTR + VISIT_INSTR + GROUND
MIN_ERR_MIN = 0.05  # floor on any timing error [min]


# ----------------------------------------------------------------------------------------- timing data

def transit_times(pid, row, exo):
    """All good transit times of one planet: instrument, time [BTJD], error [d], group (sector / quarter /
    campaign / visit)."""
    out = []
    base = PROD / search.safe_name(pid)
    for instr in LC_INSTR + VISIT_INSTR:
        f = base / instr / "transits.csv"
        if not f.exists():
            continue
        d = pd.read_csv(f)
        if "good" not in d or "Tc" not in d:
            continue
        d = d[d.good.fillna(False).astype(bool) & d.Tc.notna() & (d.Tc_err > 0)]
        for r in d.itertuples():
            out.append(dict(instr=instr, tc=r.Tc, err=r.Tc_err,
                            group=str(getattr(r, "group", getattr(r, "visit", "")))))
    if isinstance(row.get("exoclock_name"), str) and exo is not None:
        e = exo[(exo.exoclock_name == row["exoclock_name"]) & exo.kind.isin(["observations", "etd", "literature"])]
        for r in e.itertuples():
            if not (r.oc_err_min > 0):
                continue
            out.append(dict(instr="literature" if r.kind == "literature" else "exoclock", tc=r.tc_btjd,
                            err=r.oc_err_min / 1440, group=r.kind))
    t = pd.DataFrame(out)
    if len(t):
        t["err"] = np.maximum(t.err, MIN_ERR_MIN / 1440)
    return t


def ephemeris_candidates(pid, row):
    """(P, T0, P_err, T0_err) candidates for numbering the epochs: every long-baseline fit of this study and every
    catalog ephemeris (ExoClock's included)."""
    c = []
    for instr in LC_INSTR:
        f = PROD / search.safe_name(pid) / instr / "summary.json"
        if f.exists():
            d = json.loads(f.read_text())
            if d.get("status") == "ok":
                c.append((d["g_P"], d["g_T0"], d.get("g_P_err") or 1e-4 * d["g_P"], d.get("g_T0_err") or 0.01))
    for e in json.loads(row["ephs"]):
        P, T0, Pe, Te = e
        if np.isfinite(P) and P > 0 and np.isfinite(T0):
            c.append((P, T0, Pe if np.isfinite(Pe) and Pe > 0 else 1e-4 * P, Te if np.isfinite(Te) and Te > 0 else 0.01))
    return c


def linfit(n, tc, err):
    """Center both coordinates before fitting widely separated epochs."""
    n, tc, err = (np.asarray(x, dtype=float) for x in (n, tc, err))
    if not np.isfinite([n, tc, err]).all() or np.any(err <= 0) or np.unique(n).size < 2:
        raise ValueError("A linear ephemeris needs two distinct epochs and finite positive errors")
    w = err**-2
    n0 = np.average(n, weights=w)
    t0 = np.average(tc, weights=w)
    x, y = n - n0, tc - t0
    var = 1 / (w @ (x*x))
    period = (w @ (x*y)) * var
    cov = np.array([[1/w.sum() + n0**2*var, -n0*var], [-n0*var, var]])
    return np.array([t0 - period*n0, period]), cov, y - period*x


SPACE = ("kepler", "k2", "tess", "corot", "cheops", "jwst")


def number_epochs(t, cands):
    """Epoch numbers from the ephemeris that is most precise over the whole span of the times (a period from a few
    TESS transits cannot number ExoClock times ten years away), then refined on all times and renumbered until
    stable."""
    t = t.copy()
    span = (t.tc.min(), t.tc.max())

    def worst(e):
        P, T0, Pe, Te = e
        n = max(abs(span[0] - T0), abs(span[1] - T0)) / P
        return np.hypot(Te, n * Pe) / P
    P, T0 = min(cands, key=worst)[:2] if cands else (np.nan, np.nan)
    for _ in range(4):
        t["n"] = np.round((t.tc - T0) / P).astype(int)
        if t.n.nunique() < 2:
            break
        # refine on all times (space-based ones alone can be a single TESS sector, too short to number ten years)
        (T0n, Pn), _, _ = linfit(t.n.values.astype(float), t.tc.values, t.err.values)
        if abs(Pn - P) < 1e-9 and abs(T0n - T0) < 1e-7:
            break
        T0, P = T0n, Pn
    t["n"] = np.round((t.tc - T0) / P).astype(int)
    return t


# ----------------------------------------------------------------------------------------- calibration

def calibrate(timing, controls):
    """Per-instrument timing error scale and offset from control planets: normalised residuals about each control
    planet's own joint ephemeris (instrument offsets free per planet would hide clock errors, so they are not)."""
    z = {k: [] for k in ALL_INSTR}
    off = {k: [] for k in ALL_INSTR}
    for pid in controls:
        t = timing.get(pid)
        if t is None or len(t) < 4 or t.instr.nunique() < 2:
            continue
        (T0, P), _, oc = linfit(t.n.values.astype(float), t.tc.values, t.err.values)
        for ins, g in t.assign(oc=oc).groupby("instr"):
            z[ins] += list(g.oc / g.err)
            w = 1 / g.err**2
            off[ins].append((np.sum(w * g.oc) / np.sum(w), 1 / np.sqrt(np.sum(w))))
    cal = {}
    for k in ALL_INSTR:
        zz = np.array(z[k])
        if len(zz) < 10:
            cal[k] = dict(scale=1.0, n=len(zz), offset_min=np.nan, offset_err_min=np.nan)
            continue
        scale = float(max(1.0, 1.4826 * np.median(np.abs(zz - np.median(zz)))))
        o = np.array(off[k])
        w = 1 / (o[:, 1] * scale) ** 2
        cal[k] = dict(scale=scale, n=int(len(zz)), n_planets=int(len(o)),
                      frac_gt5=float(np.mean(np.abs(zz) / scale > 5)),
                      offset_min=float(1440 * np.sum(w * o[:, 0]) / np.sum(w)),
                      offset_err_min=float(1440 / np.sqrt(np.sum(w))),
                      offset_median_min=float(1440 * np.median(o[:, 0])))
    return cal


# ----------------------------------------------------------------------------------------- per planet

def extra_scatter_limit(oc, err, q=0.95, *, epochs=None):
    """Reduced-chi-square estimate and one-sided upper limit on iid Gaussian jitter.

    At the true jitter the minimized weighted RSS is exactly chi-square(n-2)
    for independent Gaussian errors with known variances. It decreases with
    jitter even when the best line changes. Invert its lower tail, clipping
    negative variance limits to zero. Pass actual epoch numbers for gaps.
    """
    y, e = np.asarray(oc, float), np.asarray(err, float)
    n = np.arange(y.size) if epochs is None else np.asarray(epochs, float)
    if (y.ndim != 1 or y.shape != e.shape or y.shape != n.shape or y.size < 3
            or not np.isfinite([y, e, n]).all() or np.any(e <= 0)
            or np.ptp(n) == 0 or not 0.5 < q < 1):
        raise ValueError("Invalid timing series or confidence level")
    x = (n - np.mean(n)) / np.ptp(n)
    y = y - np.mean(y)

    def rss(s):
        w = 1 / (e**2 + s**2)
        xm = x - np.average(x, weights=w)
        slope = np.sum(w * xm * y) / np.sum(w * xm**2)
        residual = y - np.average(y, weights=w) - slope * xm
        return float(np.sum(w * residual**2))

    def solve(target):
        if rss(0.) <= target:
            return 0.
        # RSS <= sum(y**2)/s**2 even with the line fixed at zero.
        upper = 2 * np.linalg.norm(y) / np.sqrt(target)
        return brentq(lambda s: rss(s) - target, 0., upper, xtol=1e-14)
    dof = len(y) - 2
    return solve(dof), solve(chi2d.isf(q, dof))


GROUND_REJECT_SIGMA = 5.0


def reject_ground(t, cal, T14):
    """Ground-based times (ExoClock network, ETD, literature) that cannot be the planet's transit: more than half a
    transit duration (and 5 sigma) off the space-based ephemeris, where space data hold >= 3 epochs. Found in this
    study: Kepler-1656 b's three ExoClock times sit on ExoClock's ephemeris while TESS puts the transits 26-30 h away,
    TOI-277 b's lie 4-6 h off with 46-min scatter against 2-min errors. Smaller offsets stay: a first version that
    also cut > 15 min removed coherent TTVs continuing past the space data (WASP-148 b, 19 times at -19 to -26 min;
    TOI-1859 b, HD 332231 b)."""
    t = t.copy()
    t["rejected"] = False
    sp = t[t.instr.isin(SPACE)]
    if sp.n.nunique() < 3:
        return t
    e = sp.err * sp.instr.map(lambda k: cal.get(k, {}).get("scale", 1.0))
    (T0, P), cov, _ = linfit(sp.n.values.astype(float), sp.tc.values, e.values)
    g = ~t.instr.isin(SPACE)
    eg = t.err[g] * t.instr[g].map(lambda k: cal.get(k, {}).get("scale", 1.0))
    A = np.vstack([np.ones(g.sum()), t.n[g].values]).T
    pv = np.einsum("ij,jk,ik->i", A, cov, A)
    oc = t.tc[g] - (T0 + P * t.n[g])
    bad = (np.abs(oc) > GROUND_REJECT_SIGMA * np.sqrt(eg**2 + pv)) & (np.abs(oc) > 0.5 * T14)
    t.loc[bad[bad].index, "rejected"] = True
    return t


def timing_tests(t, cal, T14):
    """Joint and per-instrument timing statistics with calibrated errors."""
    t = reject_ground(t, cal, T14)
    n_rej = int(t.rejected.sum())
    t = t[~t.rejected].copy()
    t["err_c"] = t.err * t.instr.map(lambda k: cal.get(k, {}).get("scale", 1.0))
    n, tc, e = t.n.values.astype(float), t.tc.values, t.err_c.values
    out = dict(n_times=len(t), n_ground_rejected=n_rej, n_epochs=int(t.n.nunique()), n_timing_instr=int(t.instr.nunique()),
               timing_instr="+".join(sorted(t.instr.unique())), baseline_yr=float(np.ptp(tc) / 365.25))
    if t.n.nunique() < 3:
        return out, t
    (T0, P), cov, oc = linfit(n, tc, e)
    t["oc"] = oc
    c2 = float(np.sum((oc / e) ** 2))
    dof = len(t) - 2
    out.update(T0=T0, P=P, P_err=float(np.sqrt(cov[1, 1])), chi2=c2, dof=dof, p_ttv=float(chi2d.sf(c2, dof)),
               oc_rms_min=float(1440 * np.sqrt(np.average(oc**2, weights=1 / e**2))))
    s_hat, s_up = extra_scatter_limit(oc, e, epochs=n)
    out.update(s_hat_min=1440 * s_hat, s95_min=1440 * s_up)
    # quadratic ephemeris (period change or a TTV period longer than the baseline)
    if t.n.nunique() >= 4:
        x = (n - n.mean()) / max(np.ptp(n), 1.0)  # scaled epoch: n**2 reaches 1e8 over Kepler-to-TESS baselines
        A = np.vstack([np.ones_like(x), x, x**2]).T
        w = 1 / e**2
        pq = np.linalg.solve(A.T @ (A * w[:, None]), A.T @ (w * tc))
        c2q = float(np.sum(((tc - A @ pq) / e) ** 2))
        out.update(dchi2_quad=c2 - c2q, p_quad=float(chi2d.sf(c2 - c2q, 1)))
    # per instrument: own chi2 about the joint ephemeris, its mean offset, and leave-one-instrument-out
    per = {}
    for ins in t.instr.unique():
        m = (t.instr == ins).values
        w = 1 / e[m] ** 2
        o = float(np.sum(w * oc[m]) / np.sum(w))
        oe = float(1 / np.sqrt(np.sum(w)))
        d = dict(n=int(m.sum()), chi2_joint=float(np.sum((oc[m] / e[m]) ** 2)), off_min=1440 * o,
                 off_err_min=1440 * oe)
        # own linear fit (needs 3+ epochs): scatter that this instrument sees by itself
        if t.n[m].nunique() >= 3:
            _, _, oc_own = linfit(n[m], tc[m], e[m])
            d["chi2_own"] = float(np.sum((oc_own / e[m]) ** 2))
            d["dof_own"] = int(m.sum() - 2)
            d["p_own"] = float(chi2d.sf(d["chi2_own"], d["dof_own"]))
        if (~m).sum() >= 2 and t.n[~m].nunique() >= 2:
            (T0o, Po), covo, _ = linfit(n[~m], tc[~m], e[~m])
            pred = T0o + Po * n[m]
            A = np.vstack([np.ones(m.sum()), n[m]]).T
            r = tc[m] - pred
            # predicted mean offset and the scatter about it (two parts: a shift, and the residual shape)
            wv = 1 / (e[m] ** 2)
            mu = np.sum(wv * r) / np.sum(wv)
            design_mean = np.average(A, weights=wv, axis=0)
            mu_err = np.sqrt(1 / np.sum(wv) + design_mean @ covo @ design_mean)
            # r has covariance diag(e_m²) + A covo A.T. The Mahalanobis
            # quadratic equals the increment in minimized RSS when adding m.
            # Sum positive terms to avoid subtracting two large RSS values.
            train_delta = (T0 + P * n[~m]) - (T0o + Po * n[~m])
            predictive_chi2 = d["chi2_joint"] + np.sum((train_delta / e[~m])**2)
            d.update(loio_off_min=1440 * mu, loio_off_sigma=float(mu / mu_err),
                     loio_chi2=float(predictive_chi2), loio_dof=int(m.sum()))
            d["loio_p"] = float(chi2d.sf(d["loio_chi2"], d["loio_dof"]))
        per[ins] = d
    out["per_instr"] = per
    own = [v for v in per.values() if "p_own" in v]
    out["n_instr_own_ttv"] = int(sum(v["p_own"] < 0.01 for v in own))
    out["n_instr_own_tested"] = len(own)
    loio = [v for v in per.values() if "loio_p" in v]
    out["n_instr_loio_dev"] = int(sum(v["loio_p"] < 0.01 for v in loio))
    out["max_abs_offset_sigma"] = float(max([abs(v["loio_off_sigma"]) for v in loio], default=np.nan))
    return out, t


# ----------------------------------------------------------------------------------------- stacks

def visit_stack(pid, instr, taus, P, T14):
    """A(tau) for the CHEOPS / JWST visits around their fitted transits (no control stacks: visits are short)."""
    base = PROD / search.safe_name(pid) / instr
    f, tf = base / "visits.npz", base / "transits.csv"
    if not f.exists() or not tf.exists():
        return None
    d = np.load(f)
    tr_ = pd.read_csv(tf)
    tr_ = tr_[(tr_.status == "ok") & tr_.good.fillna(False).astype(bool)]
    if tr_.empty:
        return None
    ts, fs, ws, cs, hds = [], [], [], [], []
    keys = sorted({k.split("_")[1] for k in d.files}, key=int)
    t14_tmpl = json.loads((base / "summary.json").read_text()).get("g_T14", T14)
    for k in keys:
        t, fl, e = d[f"t_{k}"], d[f"flat_{k}"], d[f"e_{k}"]
        row = tr_.iloc[np.argmin(np.abs(tr_.Tc.values - np.median(t)))]
        if abs(row.Tc - np.median(t)) > 1.0:  # this visit's transit was not a good one
            continue
        ts.append(t)
        fs.append(fl)
        ws.append(1 / (e * row.beta) ** 2)  # white errors times the visit's red-noise factor
        cs.append(row.Tc)
        # the visit's own transit duration (its template's, stretched by the fit): the reference instrument's can be
        # short (K2-18 b: TESS 2.3 h against 2.7 h, which put JWST's ingress and egress into the "moon" stack)
        hds.append(0.5 * t14_tmpl * row.s)
    if not ws:
        return None
    hd = 0.5 * T14
    x, r, w = [], [], []
    for t, fl, ww, c, h in zip(ts, fs, ws, cs, hds):
        dx = t - c
        m = np.abs(dx) > max(h, hd) * 1.05 + 2 * 60 / 86400
        x.append(dx[m])
        r.append(fl[m] - 1)
        w.append(ww[m])
    x, r, w = np.concatenate(x), np.concatenate(r), np.concatenate(w)
    keep = np.abs(x) < taus.max() + hd + max(0.5 * T14, 0.1)
    if keep.sum() < 30:
        return None
    A, sA = multi_lc.ose_profile(x[keep], r[keep], w[keep], hd, taus)
    # the visit covers only |x| <= its half-span: taus beyond it are not constrained by these data
    reach = np.max(np.abs(x[keep]))
    ok = taus < reach - hd
    return dict(taus=taus, A=A, sA=sA, tau_ok=ok, A_ctrl=np.zeros((0, len(taus))), sA_ctrl=np.zeros((0, len(taus))))


def joint_stack(pid, rng, n_draw=1000, exclude=None):
    """Combine every instrument's moon-wing amplitudes on the planet's common tau grid (without `exclude`)."""
    st = {}
    ref = None
    for instr in LC_INSTR:
        if instr == exclude:
            continue
        f = PROD / search.safe_name(pid) / instr / "stack.npz"
        if f.exists():
            d = dict(np.load(f))
            st[instr] = d
            s = json.loads((f.parent / "summary.json").read_text())
            if ref is None or s["g_snr"] > ref["g_snr"]:
                ref = s
    if ref is None:
        return None
    taus = multi_lc.tau_grid(ref["tau_roche_d"], ref["tau_max_d"])
    for instr in VISIT_INSTR:
        if instr == exclude:
            continue
        v = visit_stack(pid, instr, taus, ref["g_P"], ref["g_T14"])
        if v is not None:
            st[instr] = v
    rows = {}
    for instr, d in st.items():
        lt = np.log(d["taus"])
        A = np.interp(np.log(taus), lt, d["A"], left=np.nan, right=np.nan)
        sA = np.interp(np.log(taus), lt, d["sA"], left=np.nan, right=np.nan)
        ok = np.interp(np.log(taus), lt, d["tau_ok"].astype(float), left=0, right=0) > 0.5
        Ac, sAc = d["A_ctrl"], d["sA_ctrl"]
        # error scale from the control stacks (red noise), at least 1
        if len(Ac) >= 5:
            zc = (Ac / sAc)[:, d["tau_ok"]] if d["tau_ok"].any() else Ac / sAc
            scale = float(max(1.0, np.nanstd(zc)))
        else:
            scale = 1.0
        good = ok & np.isfinite(A) & np.isfinite(sA) & (sA > 0)
        rows[instr] = dict(A=np.where(good, A, np.nan), sA=np.where(good, sA * scale, np.nan), scale=scale,
                           ctrl=(np.array([np.interp(np.log(taus), lt, a) for a in Ac]) if len(Ac) else None),
                           sctrl=(np.array([np.interp(np.log(taus), lt, a) for a in sAc]) * scale if len(Ac) else None))
    if not rows:
        return None

    def combine(As, sAs):
        w = np.array([np.where(np.isfinite(s), 1 / s**2, 0) for s in sAs])
        a = np.array([np.nan_to_num(x) for x in As])
        W = w.sum(0)
        with np.errstate(invalid="ignore", divide="ignore"):
            return np.where(W > 0, (w * a).sum(0) / W, np.nan), np.where(W > 0, 1 / np.sqrt(W), np.nan)

    names = list(rows)
    AJ, sJ = combine([rows[k]["A"] for k in names], [rows[k]["sA"] for k in names])
    snr = AJ / sJ
    if not np.isfinite(snr).any():
        return None
    j = int(np.nanargmax(snr))
    # null: each instrument's control stacks drawn at random (or Gaussian draws without controls)
    null = np.empty(n_draw)
    for i in range(n_draw):
        As, sAs = [], []
        for k in names:
            r = rows[k]
            if r["ctrl"] is not None and len(r["ctrl"]) >= 5:
                c = rng.integers(len(r["ctrl"]))
                As.append(np.where(np.isfinite(r["A"]), r["ctrl"][c], np.nan))
                sAs.append(np.where(np.isfinite(r["sA"]), r["sctrl"][c], np.nan))
            else:
                As.append(np.where(np.isfinite(r["A"]), rng.normal(0, np.nan_to_num(r["sA"], nan=1.0)), np.nan))
                sAs.append(r["sA"])
        a, s = combine(As, sAs)
        null[i] = np.nanmax(a / s) if np.isfinite(a / s).any() else -np.inf
    per = {k: dict(A_ppm=1e6 * rows[k]["A"][j], sA_ppm=1e6 * rows[k]["sA"][j], scale=rows[k]["scale"],
                   snr=float(rows[k]["A"][j] / rows[k]["sA"][j]) if np.isfinite(rows[k]["A"][j]) else np.nan)
           for k in names}
    fin = [k for k in names if np.isfinite(per[k]["A_ppm"])]
    c2 = float(sum(((per[k]["A_ppm"] - 1e6 * AJ[j]) / per[k]["sA_ppm"]) ** 2 for k in fin))
    # 95 % upper limit on the moon's depth: the largest over tau (conservative)
    A95 = np.nanmax(np.maximum(AJ, 0) + 1.645 * sJ)
    return dict(stack_instr="+".join(names), stack_snr=float(snr[j]), stack_tau_d=float(taus[j]),
                stack_A_ppm=float(1e6 * AJ[j]), stack_sA_ppm=float(1e6 * sJ[j]),
                stack_fap=float((1 + np.sum(null >= snr[j])) / (1 + n_draw)) if n_draw else np.nan,
                stack_consistency_chi2=c2, stack_consistency_dof=max(len(fin) - 1, 0),
                stack_consistency_p=float(chi2d.sf(c2, len(fin) - 1)) if len(fin) > 1 else np.nan,
                stack_A95_ppm=float(1e6 * A95), stack_per_instr=per,
                stack_n_pos=int(sum(per[k]["A_ppm"] > 0 for k in fin)), stack_n_instr=len(fin),
                taus=taus, AJ=AJ, sJ=sJ, ref_instr=ref["instr"])


# ----------------------------------------------------------------------------------------- mass and radius

def _mass_at_distance(displacement, a_s, mp):
    """Solve displacement = a_s q/(1+q) for mass, with a_s held fixed."""
    if not 0 <= displacement < a_s:
        return np.nan
    return mp * displacement / (a_s - displacement)


def timing_amplitude_limit(epochs, tc, errors, cycles, confidence=0.95):
    """Conservative upper bound on a circular timing sinusoid of known frequency.

    Regress sine and cosine after removing an arbitrary linear ephemeris from
    observations and both columns. A circle enclosing their joint confidence
    ellipse bounds every phase. With an unresolved quadrature (including
    phase lock) there is no phase-independent upper limit.
    """
    n, t, e = (np.asarray(x, float) for x in (epochs, tc, errors))
    if (len(n) < 4 or np.unique(n).size < 4 or not np.isfinite([n, t, e]).all()
            or np.any(e <= 0) or not np.isfinite(cycles)):
        return np.nan
    n = n - n.min()
    phi = 2*np.pi * np.remainder(n * (cycles - round(cycles)), 1.)
    design = np.column_stack((np.ones(len(n)), n / n.max())) / e[:, None]
    q, _ = np.linalg.qr(design)
    x = np.column_stack((np.sin(phi), np.cos(phi))) / e[:, None]
    y = (t - t.mean()) / e
    u, singular, _ = np.linalg.svd(x - q @ (q.T @ x), full_matrices=False)
    if singular[-1] < 1e-10 * np.linalg.norm(x):
        return np.nan
    estimate = (u.T @ (y - q @ (q.T @ y))) / singular
    return np.linalg.norm(estimate) + np.sqrt(chi2d.ppf(confidence, 2)) / singular[-1]


def _mass_at_period(amp_days, velocity, moon):
    """Convert projected timing amplitude to mass at a fixed circular period."""
    if not np.isfinite(amp_days) or amp_days < 0 or moon.get("ecc_moon", 0) != 0:
        return np.nan
    node, inc = np.deg2rad([moon["Omega_moon"], moon["i_moon"]])
    projected = np.hypot(np.cos(node), np.sin(node)*np.cos(inc))
    if projected < 1e-10:
        return np.nan
    mp = moon["M_planet"]
    a0 = (G * mp * (moon["per_moon"] * 86400 / (2*np.pi))**2)**(1/3)
    z = amp_days * 86400 * velocity / (projected * a0)
    # a_s = a0 (1+q)^(1/3), and 4 z^3 brackets the root for q >= 1.
    return mp * brentq(lambda q: q / (1 + q)**(2/3) - z, 0., max(1., 4*z**3))


def moon_limits(row, ref, s95_d, A95):
    """Upper limits on the moon's mass (timing) at 0.1 / 0.25 / 0.49 Hill radii and on its radius (stack)."""
    Ms = ref.get("ms", np.nan)
    Rs = ref.get("rs", np.nan)
    Mp = ref["mp_used_me"] * M_EARTH
    P = ref["g_P"]
    a_p = semi_major_axis(P, Ms)
    v_p = 2 * np.pi * a_p / (P * 86400)
    R_H = a_p * (Mp / (3 * Ms * M_SUN)) ** (1 / 3)
    out = {}
    for fr in (0.1, 0.25, 0.49):
        a_s = fr * R_H
        out[f"m95_me_{int(fr * 100):02d}"] = _mass_at_distance(
            np.sqrt(2) * s95_d * 86400 * v_p, a_s, Mp) / M_EARTH
    out["r95_re"] = float(Rs * R_SUN * np.sqrt(max(A95, 0) * 1e-6) / R_EARTH) if np.isfinite(A95) else np.nan
    out["a_hill_rp"] = float(R_H / (ref["g_k"] * Rs * R_SUN))
    return out


def independent_limits(pid, exclude, timing_all, cal, rng, *, cycles=None):
    """Timing scatter and stack limits from every instrument except `exclude` (the one that found the signal):
    s95 [d] from the other instruments' transit times about their own linear ephemeris, A95 [ppm] from the other
    instruments' combined stack."""
    out = dict(s95_d=np.nan, timing_amp95_d=np.nan, A95_ppm=np.nan, timing_instr_wo="", stack_instr_wo="")
    t = timing_all[(timing_all.pid == pid) & (timing_all.instr != exclude)] if timing_all is not None else None
    if t is not None and len(t) >= 3 and t.n.nunique() >= 3:
        e = t.err * t.instr.map(lambda k: cal.get(k, {}).get("scale", 1.0))
        _, _, oc = linfit(t.n.values.astype(float), t.tc.values, e.values)
        out["s95_d"] = extra_scatter_limit(oc, e.values, epochs=t.n.values)[1]
        if cycles is not None:
            out["timing_amp95_d"] = timing_amplitude_limit(t.n, t.tc, e, cycles)
        out["timing_instr_wo"] = "+".join(sorted(t.instr.unique()))
    js = joint_stack(pid, rng, n_draw=0, exclude=exclude)
    if js is not None:
        out["A95_ppm"] = js["stack_A95_ppm"]
        out["stack_instr_wo"] = js["stack_instr"]
    return out


def moon_vs_limits(moon, ref, lim):
    """A Pandora moon (det_best) against the other instruments' limits: the mass the timing allows at the moon's
    own distance, and the radius the stack allows."""
    Mp = moon["M_planet"]
    a_s = (G * (Mp + moon["M_moon"]) * (moon["per_moon"] * 86400) ** 2 / (4 * np.pi**2)) ** (1 / 3)
    Ms = ref["ms"] if np.isfinite(ref.get("ms", np.nan)) else 1.0
    a_p = semi_major_axis(ref["g_P"], Ms)
    v_p = 2 * np.pi * a_p / (ref["g_P"] * 86400)
    m_lim = _mass_at_period(lim.get("timing_amp95_d", np.nan), v_p, moon)
    random_phase_scale = _mass_at_distance(np.sqrt(2) * lim["s95_d"] * 86400 * v_p, a_s, Mp)
    r_fit = moon["r_moon"] * moon["R_star"]
    r_lim = moon["R_star"] * np.sqrt(max(lim["A95_ppm"], 0) * 1e-6) if np.isfinite(lim["A95_ppm"]) else np.nan
    return dict(M_fit_me=moon["M_moon"] / M_EARTH, M_random_phase_me=random_phase_scale / M_EARTH,
                mass_testable=bool(np.isfinite(m_lim)), M_lim_me=m_lim / M_EARTH if np.isfinite(m_lim) else np.nan,
                R_fit_re=r_fit / R_EARTH, R_lim_re=r_lim / R_EARTH if np.isfinite(r_lim) else np.nan,
                a_moon_rp=a_s / (moon["r_planet"] * moon["R_star"]),
                mass_excluded=bool(np.isfinite(m_lim) and moon["M_moon"] > m_lim),
                radius_excluded=bool(np.isfinite(r_lim) and r_fit > r_lim))


def run_moon_limits(seed=5):
    """Every single-instrument Pandora moon on a sample planet against the other instruments' limits."""
    from . import multi_replicate as R
    cal = json.loads((multi.OUT / "timing_calibration.json").read_text())
    ta = pd.read_csv(multi.OUT / "transit_times_all.csv")
    smp = pd.read_csv(multi.OUT / "sample.csv").set_index("pid")
    rng = np.random.default_rng(seed)
    rows = []
    for s in R.signals():
        ref = R.load_summary(s["pid"], s["instr"])
        ref = ref | dict(ms=smp.loc[s["pid"], "ms"] if s["pid"] in smp.index else np.nan)
        lim = independent_limits(s["pid"], s["instr"], ta, cal, rng,
                                 cycles=ref["g_P"] / s["moon"]["per_moon"])
        r = dict(pid=s["pid"], A=s["instr"], dlnz=s["dlnz"], cand=s["det_candidate"], **lim,
                 **moon_vs_limits(s["moon"], ref, lim))
        r["dens_fit_gcc"] = (r["M_fit_me"] * M_EARTH / (4 / 3 * np.pi * (r["R_fit_re"] * R_EARTH) ** 3) / 1000
                             if r["R_fit_re"] > 0 else np.nan)
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(multi.OUT / "moon_limits.csv", index=False)
    return df


# ----------------------------------------------------------------------------------------- driver

def gather():
    smp = pd.read_csv(multi.OUT / "sample.csv")
    exo_f = multi.OUT / "exoclock_times.csv"
    exo = pd.read_csv(exo_f) if exo_f.exists() else None
    timing = {}
    for row in smp.to_dict("records"):
        t = transit_times(row["pid"], row, exo)
        if len(t) == 0:
            continue
        timing[row["pid"]] = number_epochs(t, ephemeris_candidates(row["pid"], row))
    return smp, timing


def control_planets(smp):
    """Single-planet systems without reported TTVs (NASA Exoplanet Archive flag), no moon room needed."""
    ttv = pd.read_csv(multi.CATALOGS / "nea_ttv_flag.csv")
    flagged = set(ttv.loc[ttv.ttv_flag == 1, "pl_name"])
    cov = pd.read_csv(multi.OUT / "coverage.csv")
    cnt = {}
    for r in cov.itertuples():
        key = (round(r.ra, 3), round(r.dec, 3))
        cnt[key] = cnt.get(key, 0) + 1
    single = smp.apply(lambda r: cnt.get((round(r.ra, 3), round(r.dec, 3)), 1) == 1, axis=1)
    return smp[single & ~smp.pl_name.isin(flagged)].pid.tolist()


def run_timing():
    smp, timing = gather()
    ctrl = control_planets(smp)
    cal = calibrate(timing, ctrl)
    (multi.OUT / "timing_calibration.json").write_text(json.dumps(cal, indent=1))
    print("calibration:", json.dumps(cal, indent=1))
    rows, allt = [], []
    dur = pd.read_csv(multi.OUT / "sample.csv").set_index("pid").dur_hr / 24
    for pid, t in timing.items():
        res, tt = timing_tests(t, cal, float(dur.get(pid, 0.1)) if np.isfinite(dur.get(pid, np.nan)) else 0.1)
        per = res.pop("per_instr", {})
        res["pid"] = pid
        res["control"] = pid in ctrl
        for ins, d in per.items():
            for k, v in d.items():
                res[f"{ins}_{k}"] = v
        rows.append(res)
        allt.append(tt.assign(pid=pid))
    df = pd.DataFrame(rows)
    df.to_csv(multi.OUT / "timing.csv", index=False)
    pd.concat(allt).to_csv(multi.OUT / "transit_times_all.csv", index=False)
    return df, cal


def run_stack(seed=7):
    smp = pd.read_csv(multi.OUT / "sample.csv")
    rng = np.random.default_rng(seed)
    rows, curves = [], {}
    for pid in smp[smp.room].pid:
        js = joint_stack(pid, rng)
        if js is None:
            continue
        per = js.pop("stack_per_instr")
        curves[pid] = dict(taus=js.pop("taus"), AJ=js.pop("AJ"), sJ=js.pop("sJ"))
        r = dict(pid=pid, **js)
        for k, v in per.items():
            for kk, vv in v.items():
                r[f"stk_{k}_{kk}"] = vv
        rows.append(r)
    df = pd.DataFrame(rows)
    df.to_csv(multi.OUT / "stack_joint.csv", index=False)
    np.savez(multi.OUT / "stack_joint_curves.npz", **{f"{search.safe_name(k)}__{kk}": vv for k, v in curves.items()
                                                       for kk, vv in v.items()})
    return df


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    what = sys.argv[1] if len(sys.argv) > 1 else "all"
    if what in ("timing", "all"):
        run_timing()
    if what in ("stack", "all"):
        run_stack()
    if what in ("limits", "all"):
        run_moon_limits()
