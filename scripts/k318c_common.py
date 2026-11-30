"""Shared helpers of the Kepler-318 c (KOI-1779.02) deep-dive (scripts/k318c_*.py, results_kepler/k318c/).

- GP noise models of several forms (kernel, per-segment offsets, flux steps, outlier clipping), fitted outside the
  transit and moon windows, and Pandora's planet+moon vs planet-only test with any of them (gp_detect_with);
- injections into the real light curve: the planet alone (as scripts/planet_only_fpr.py) or the planet with the
  moon that the default test fitted to the real transits (det_best), at another phase, with the moon radius scaled.
"""
import json
import os
import warnings

import numpy as np

os.environ.setdefault("EXOMOONS_RUN", "kepler")
warnings.filterwarnings("ignore")

PID = "KOI-1779.02"
_CTX = {}


def context():
    """vet._context of Kepler-318 c, cached per process."""
    if "c" not in _CTX:
        from exomoons import vet
        _CTX["c"] = vet._context(PID)
    return _CTX["c"]


def best_fit():
    """Best-fit parameters of the default test on the real transits: {"moon": {...}, "planet": {...}}."""
    from exomoons import search
    s = json.loads((search.OUT / search.safe_name(PID) / "summary.json").read_text())
    return s["extra"]["det_best"]


# ------------------------------------------------------------------------------------------ cadence selection

MAX_RUN = 2         # upper outliers removed only in runs of at most this many consecutive cadences
HOLE_H = 2.0        # gap-clean: drop transits with a hole longer than this [h] ...
HOLE_REACH_D = 0.455  # ... within this distance [d] of mid-transit (fit window 0.195 d + half the 4 T14 biweight)
DROP_HALF_D = 0.325   # data dropped around such a transit (fit window + T14, as the real-transit mask of the fakes)


def _runs(mask):
    """Length of the run of consecutive True values each element belongs to (0 where False)."""
    out = np.zeros(len(mask), int)
    i = 0
    while i < len(mask):
        if mask[i]:
            j = i
            while j < len(mask) and mask[j]:
                j += 1
            out[i:j] = j - i
            i = j
        else:
            i += 1
    return out


def first_pass_ok(st, t0_shift=None, flux=None, g=None):
    """search.first_pass's cadence rejection (ok0): flux more than 5 sigma ABOVE the first-pass biweight trend.
    t0_shift: recompute it with Kepler-318 c's first-pass mask moved by this many days (and on `flux`), as the
    original pipeline would have done had the transit been there (the 'origfair' false alarms)."""
    from wotan import flatten
    from exomoons import search
    from exomoons import transit as tr
    if t0_shift is None:
        return st["ok0"], st["flat0"], st["sig0"]
    lcd, pl, durs = st["lcd"], st["pl"], st["durs"]
    t = lcd.time
    mask = np.zeros(len(t), bool)
    for p in pl.itertuples():
        sp = min(p.sigma_t_pred_hr / 24, 1.0) if np.isfinite(p.sigma_t_pred_hr) else 0.1
        hw = 0.75 * durs[p.pid] + 2 * sp
        t0 = p.t0 + (t0_shift if p.pid == PID else 0.0)
        mask |= np.abs(tr.phase(t, t0, p.period)) < hw
    wl = max(3 * max(durs.values()), 0.5)
    flat0 = flatten(t, flux, method="biweight", window_length=wl, mask=mask, break_tolerance=0.5)
    sig0 = search.sector_sigma(lcd.sector, flat0, mask)
    ok0 = np.isfinite(flat0) & np.isfinite(sig0) & (sig0 > 0) & (flat0 < 1 + 5 * np.nan_to_num(sig0, nan=1))
    return ok0, flat0, sig0


def other_planets_keep(c):
    """search.planet_keep without the first-pass rejection: Kepler-318 b's transits removed."""
    from exomoons import transit as tr
    st, t = c["st"], c["lcd"].time
    keep = np.ones(len(t), bool)
    for q in st["pl"].itertuples():
        if q.pid == PID:
            continue
        gq, wq = st["fits"][q.pid]
        keep &= np.abs(tr.phase(t, gq["T0"], gq["P"])) > 0.75 * gq["T14"] + 0.02
    return keep


def fixed_ok(ok0, flat0):
    """The corrected rejection: only isolated upper outliers (runs of <= MAX_RUN cadences, e.g. cosmic rays); longer
    runs are stellar variability that the first-pass biweight lags behind (Kepler-318 c: up to 10 cadences beside
    a transit), and removing them leaves one-sided holes that the default detrending bridges badly."""
    bad = ~ok0 & np.isfinite(flat0)
    isolated = bad & (_runs(bad) <= MAX_RUN)
    return np.isfinite(flat0) & ~isolated


def gap_clean(keep, t, T0, P, hole_h=HOLE_H):
    """Drop the transits (data within DROP_HALF_D) whose surroundings (+-HOLE_REACH_D) have a hole in the used
    cadences longer than hole_h: Kepler downlinks and quarter edges, flagged cadences, the other planet's masked
    transits, rejected cadences. Returns (keep, list of dropped epochs, list of kept epochs)."""
    from exomoons import transit as tr
    tk = np.sort(t[keep])
    ep_all = np.round((t - T0) / P).astype(int)
    out = keep.copy()
    dropped, kept = [], []
    for n in np.unique(ep_all[keep & (np.abs(tr.phase(t, T0, P)) < HOLE_REACH_D)]):
        tc = T0 + n * P
        a = tk[np.abs(tk - tc) < HOLE_REACH_D]
        edges = np.concatenate([[tc - HOLE_REACH_D], a, [tc + HOLE_REACH_D]])
        if 24 * np.max(np.diff(edges)) > hole_h:
            out &= ~(np.abs(t - tc) < DROP_HALF_D)
            dropped.append(int(n))
        else:
            kept.append(int(n))
    return out, dropped, kept


def keep_for(c, mode, T0=None, flux=None, t0_shift=None):
    """Cadences for one analysis mode:
       orig      the search's (first-pass rejection ok0 + Kepler-318 b masked);
       origfair  as orig, but ok0 recomputed with the first-pass mask at the (fake) transit, on the injected flux;
       fix       ok0 replaced by fixed_ok (isolated outliers only);
       fixclean  fix + gap_clean (transits beside holes > 2 h dropped)."""
    st, g, lcd = c["st"], c["g"], c["lcd"]
    T0 = g["T0"] if T0 is None else T0
    if mode == "orig":
        return c["keep"], {}
    if mode == "origfair":
        ok0, _, _ = first_pass_ok(st, t0_shift=t0_shift, flux=flux)
        return ok0 & other_planets_keep(c), {}
    ok = fixed_ok(st["ok0"], st["flat0"]) & other_planets_keep(c)
    if mode == "fix":
        return ok, {}
    if mode == "fixclean":
        k2, dropped, kept = gap_clean(ok, lcd.time, T0, g["P"])
        return k2, dict(n_dropped=len(dropped), n_kept=len(kept), dropped=dropped)
    raise ValueError(mode)


# ------------------------------------------------------------------------------------------ GP noise models

VARIANTS = {
    # name: GP.fit keyword arguments (mask: the transit and moon windows, as vet._gp_detect)
    "sho": dict(kernel="sho"),                       # the screening's GP rerun (one SHO term, Q = 1/sqrt(2))
    "sho_q": dict(kernel="sho_q"),                   # one SHO term, Q fitted
    "sho2": dict(kernel="sho2"),                     # two SHO terms (slow + fast)
    "rotation": dict(kernel="rotation"),             # rotation term + SHO
    "sho_seg": dict(kernel="sho", baseline="offset", gap=0.5),          # independent segments across data gaps
    "sho_steps": dict(kernel="sho", baseline="offset", gap=0.5, steps=True),  # + flux steps (SPSDs)
    "sho_clip": dict(kernel="sho", clip=True),       # + flares / outliers removed
    "sho2_full": dict(kernel="sho2", baseline="offset", gap=0.5, steps=True, clip=True),
    "sho_q_full": dict(kernel="sho_q", baseline="offset", gap=0.5, steps=True, clip=True),
    "rotation_full": dict(kernel="rotation", baseline="offset", gap=0.5, steps=True, clip=True),
}
N_HYPER = {"sho": 3, "sho_q": 4, "sho2": 5, "rotation": 7}   # amp, tau, (Q), err_scale ...; rotation: 5 + SHO 2


def near_mask(t, g, p):
    """The transit and moon windows (as vet._gp_detect): |phase| < moon reach + 1.5 T14."""
    import pandoramoon as pandora
    from exomoons import search
    from exomoons import transit as tr
    from exomoons.physics import M_SUN
    priors, _, _ = search.planet_priors(p, g, t)
    reach = pandora.moon_reach(per_bary=g["P"], priors=priors, M_star=float(p.ms) * M_SUN)
    return np.abs(tr.phase(t, g["T0"], g["P"])) < reach + 1.5 * g["T14"], reach


def fit_gp(t, f, e, mask, variant):
    from pandoramoon.gp import GP
    kw = dict(VARIANTS[variant])
    if kw.get("steps"):
        kw["steps"] = dict(min_sep=max(0.5, 2 * 0.13))
    return GP.fit(t, f, e, mask=mask, **kw)


def gp_detect_with(c, variant="sho", gp=None, seed=1, light=False):
    """Pandora's test with a simultaneous GP of the given form on the light curve that was not detrended first
    (vet._gp_detect generalised): the GP is fitted outside the transit and moon windows; outliers flagged by the
    fit (clip) are left out of the likelihood. Returns ln B, candidate, the GP's description and the fit's nll."""
    import pandoramoon as pandora
    from exomoons import search
    p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
    t, f, e, cad = lcd.time[keep], lcd.flux[keep].copy(), lcd.err[keep], lcd.cadence_s[keep]
    priors, _, _ = search.planet_priors(p, g, t)
    if light:  # massless moon (vet._massless_moon): only the moon's own transits, not the planet's wobble
        from exomoons.vet import LIGHT_MASS_FRACTION
        priors = dict(priors, M_moon=pandora.Uniform(0.0, LIGHT_MASS_FRACTION * priors["M_planet"].lo))
    near, _ = near_mask(t, g, p)
    out = dict(variant=variant, light=light)
    try:
        if gp is None:
            gp = fit_gp(t, f, e, near, variant)
        outl = getattr(gp, "outliers", None)
        if outl is not None and outl.any():
            f = np.where(outl, np.nan, f)
        k = 5 if cad.max() >= 600 else 1
        off = (np.arange(k) + 0.5 - k / 2) / k
        ts = (t[:, None] + off[None, :] * (cad[:, None] / 86400)).ravel() if k > 1 else t
        good = np.isfinite(f)
        if k > 1:
            ts = ts.reshape(len(t), k)[good].ravel()
        else:
            ts = ts[good]
        like = pandora.Likelihood(ts, f[good], e[good], epoch_distance=g["P"], supersampling_factor=k, gp=gp)
        det = search.detect_screen(like, priors, seed=seed)
    except (IndexError, RuntimeError, ValueError, FloatingPointError) as ex:
        out["error"] = f"{type(ex).__name__}: {ex}"
        return out
    out.update(dlnz=det["dlnz"], candidate=bool(det["candidate"]), jk_passed=bool(det["jackknife"]["passed"]),
               gp=repr(gp), fit_nll=getattr(gp, "fit_nll", np.nan),
               n_outliers=int(outl.sum()) if outl is not None else 0,
               n_steps=int(len(getattr(gp, "steps", []))))
    for kname, v in det["moon"].items():
        out[f"moon_{kname.replace('/', '_over_')}"] = v[0]
    return out


# ------------------------------------------------------------------------------------------ injections

def _supersampled(t, cad):
    t = np.ascontiguousarray(t, dtype=float)
    cad = np.asarray(cad, float)
    k = 5 if cad.max() >= 600 else 1
    off = (np.arange(k) + 0.5 - k / 2) / k
    return np.ascontiguousarray((t[:, None] + off[None, :] * (cad[:, None] / 86400)).ravel()), k


def model_flux(par, t, cad, shift=0.0, r_moon_scale=1.0, moon=True):
    """Pandora flux (planet + moon, or the planet alone) of a parameter dict as in det_best, moved by `shift` days,
    averaged over each exposure. Returns (planet-only flux, total flux)."""
    import pandoramoon as pandora
    ts, k = _supersampled(t, cad)
    q = dict(par)
    q["t0_bary"] = q["t0_bary"] + shift
    if not moon:
        q.update(r_moon=0.0, M_moon=0.0)
    else:
        q["r_moon"] = q["r_moon"] * r_moon_scale
    args = [q[n] for n in ["u1", "u2", "R_star", "per_bary", "a_bary", "r_planet", "b_bary", "w_bary", "ecc_bary",
                           "t0_bary", "t0_bary_offset", "M_planet", "r_moon", "per_moon", "tau_moon", "Omega_moon",
                           "i_moon", "ecc_moon", "w_moon", "M_moon"]]
    fp, fm, ft = pandora.pandora_flux(*args, q["per_bary"], k, 0.0, 1.0, ts)  # averaged to the output cadence
    return np.asarray(fp), np.asarray(ft)


def shifted_copy(c, shift, factor):
    """The light curve times `factor`, with the planet's ephemeris moved by `shift` days. Returns (p, g, lc, notreal):
    notreal is False within the fit window + T14 of the real transits (to be left out, as scripts/planet_only_fpr.py),
    to be combined with a cadence selection (keep_for)."""
    from exomoons import transit as tr
    p, g, lcd, keep, row = c["p"], c["g"], c["lcd"], c["keep"], c["row"]
    half = float(row.get("fit_halfwidth_d") or 2 * g["T14"]) + g["T14"]
    real = np.abs(tr.phase(lcd.time, g["T0"], g["P"])) < half
    lc2 = lcd.select(np.ones(len(lcd), bool))
    lc2.flux = lcd.flux * factor
    g2 = dict(g, T0=g["T0"] + shift)
    p2 = p.copy()
    p2["t0"] = p.t0 + shift
    return p2, g2, lc2, (~real if shift != 0 else np.ones(len(lcd), bool))
