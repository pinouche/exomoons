"""Exomoon search over all planets with downloaded data.

Per star: load and clean the light curves, refine each planet's ephemeris on our data, then per planet
(other planets' transits removed): Pandora's detrending around the transits, per-transit fits
(TTV / TDV / depth), the stacked moon-wing test with control stacks, and Pandora's first-look
planet+moon vs planet-only Bayes factor with its epoch jackknife.
"""
import json
import os
import re
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from . import dilution, lc as lcmod
from . import ose, transit as tr, ttv
from .config import CLIP_RUN_MAX_S, GAUNTLET, MIN_TRANSITS, MISSION, RESULTS
from .physics import (HILL_STABLE_FRACTION, M_EARTH, M_SUN, R_EARTH, R_SUN, hill_time, ld_quadratic, mass_from_radius,
                      semi_major_axis)

if MISSION == "jwst":  # JWST visits: per-visit systematics in place of the biweight detrending (jwst.py)
    from . import jwst as _jwst
    _jwst.install()

if GAUNTLET == "v2":
    from . import gauntlet2  # validate the rules before any per-planet error handling

OUT = RESULTS / "search"
MIN_SNR = 7.0
_G = {}


def safe_name(pid):
    return re.sub(r"[^A-Za-z0-9._-]+", "_", pid)


def robust_sigma(x):
    x = x[np.isfinite(x)]
    return 1.4826 * np.median(np.abs(x - np.median(x))) if len(x) else np.nan


def sector_sigma(sector, flat, exclude):
    sig = np.full(len(flat), np.nan)
    for s in np.unique(sector):
        m = sector == s
        mm = m & ~exclude & np.isfinite(flat)
        if mm.sum() > 50:
            sig[m] = robust_sigma(flat[mm])
    return sig


def long_runs(t, cadence_s, flat0, sig0, max_s):
    """Cadences that the first pass rejects as > 5 sigma above its trend AND that belong to a run of such cadences
    lasting longer than max_s [s]: stellar variability the trend lags behind (beside masked transits most of all),
    not outliers. A run ends at a gap of more than two cadences. Cosmic rays and short flares (runs <= max_s) are
    not in it."""
    up = np.isfinite(flat0) & np.isfinite(sig0) & (sig0 > 0) & (flat0 >= 1 + 5 * np.nan_to_num(sig0, nan=1))
    out = np.zeros(len(t), bool)
    if not up.any():
        return out
    cad = np.broadcast_to(np.asarray(cadence_s, float), t.shape)
    idx = np.flatnonzero(up)
    # a new run starts where the previous rejected cadence is not the previous point, or lies > 2 cadences earlier
    new = np.ones(len(idx), bool)
    new[1:] = (np.diff(idx) > 1) | (np.diff(t[idx]) * 86400 > 2 * cad[idx[1:]])
    run = np.cumsum(new) - 1
    dur = np.bincount(run, weights=cad[idx])
    out[idx[dur[run] > max_s]] = True
    return out


def catalog_duration(p):
    if np.isfinite(p.dur_hr) and p.dur_hr > 0:
        return p.dur_hr / 24
    aR = semi_major_axis(p.period, p.ms) / (p.rs * R_SUN)
    return p.period / np.pi * np.arcsin(min(1.0, 1.0 / aR))


def priority(p):
    return bool(p.rp_re >= 4 and p.period >= 10 and p.tmag <= 12)


# ----------------------------------------------------------------------------------- per planet

def fit_planet(p, t, flat0, sig0, cad, ok0, span, dur):
    P, T0 = p.period, p.t0
    Tref0 = T0 + np.round((np.median(t) - T0) / P) * P
    sp = p.sigma_t_pred_hr / 24 if np.isfinite(p.sigma_t_pred_hr) else 0.1
    # at least +-1 T14 and +-2 h: catalog errors understate the drift of planets with large TTVs
    half = min(max(3 * sp, dur, 2 / 24), 0.5 * P)
    near = ok0 & (np.abs(tr.phase(t, Tref0, P)) < half + 1.5 * dur)
    if near.sum() < 30:
        return None, "no_transit_data"
    w = 1 / sig0**2
    Tref, Pb, _ = tr.box_search(t[near], flat0[near], w[near], P, Tref0, dur, half, p.period_err, span)
    win = ok0 & (np.abs(tr.phase(t, Tref, Pb)) < max(1.5 * dur, 0.5 * dur + 0.1))
    if win.sum() < 30:
        return None, "no_transit_data"
    k0 = np.sqrt(p.depth_ppm * 1e-6) if np.isfinite(p.depth_ppm) and p.depth_ppm > 0 else p.rp_re / (109.2 * p.rs)
    g = tr.fit_global(t[win], flat0[win], sig0[win], cad[win], Tref, Pb, k0, dur, ld_quadratic(p.teff))
    if g is None:
        return None, "fit_failed"
    if MISSION == "jwst":  # one JWST transit does not measure the period: the catalog's
        g = _jwst.single_visit_period(p, g, t[win])
    if g["snr"] < MIN_SNR:
        return g, "low_snr"
    # a duration far from the catalog's suggests a wrong signal, unless the fit is a strong detection
    # (some catalog durations are simply wrong, e.g. WASP-132 b)
    strong_clean = g["snr"] >= 15 and g["b"] < 1 - g["k"] and g["k"] < 0.3
    if not 0.33 < g["T14"] / dur < 3 and not strong_clean:
        return g, "duration_mismatch"
    return g, "ok"


# Wider planet priors for the "wide" screening rerun (signals whose posterior piles up at a planet prior edge, for
# which Pandora warns that the Bayes factor is unreliable): a/R* 0.15-6 x Kepler's law (stellar density off by up
# to ~15x, or e up to ~0.8), planet radius 0.25-2 x, period +-20 sigma, transit-time offset +-max(0.2 d, T14 / 4).
WIDE_PRIORS = dict(a_bary_lo=0.15, a_bary_hi=6.0, r_planet_lo=0.25, r_planet_hi=2.0, per_bary_err_sigmas=20.0)


# set by vet.vet_pandora_part while it screens a signal whose search fit hit a planet prior edge: every rerun of
# that signal then uses the wider priors (with the default ones its reruns inherit the same unreliable Bayes factor)
FORCE_WIDE = False
# a screening rerun that loses the signal is repeated once with Pandora's largest first-look budget: at recall 0.95
# each detect() misses ~5 % of well-detectable moons, and a signal meets ~10 reruns, so without the repeat a real
# moon (end-to-end injections: a 6 R_earth moon, ln B 3580, "gone" without its two strongest of 50 transits)
# would be rejected by sampler misses alone
RETRY_RECALL = 0.999
# Near-threshold screening decisions by the median of several seeds (default on; EXOMOONS_SEED_MEDIAN=0 restores the
# single-run rule of the runs made before it). Added 2026-12-01 after HD 207897 b (TOI-1611.01): its aligned test
# without the strongest transit gave 3.96 in the screening (threshold 2.8), but 1.3 on average over 9 seeds at recall
# 0.95 and 2.5 over 5 at 0.999; the single retry above only ever re-tests a failure, so a borderline signal had two
# chances to pass and a borderline pass was never checked. With the rule, any rerun whose ln B lands within
# MEDIAN_MARGIN of its threshold, passing or failing, is decided by the median of MEDIAN_RUNS runs at MEDIAN_RECALL
# (each with its own seeds); the reported result is that median run (its jackknife, moon and warnings).
SEED_MEDIAN = os.environ.get("EXOMOONS_SEED_MEDIAN", "1") == "1"
MEDIAN_MARGIN = float(os.environ.get("EXOMOONS_MEDIAN_MARGIN", "3.0"))
MEDIAN_RUNS = int(os.environ.get("EXOMOONS_MEDIAN_RUNS", "5"))
MEDIAN_RECALL = 0.999
if MEDIAN_RUNS < 1 or MEDIAN_RUNS % 2 == 0:
    raise ValueError("EXOMOONS_MEDIAN_RUNS must be odd, so that the median is one of the runs")


def detect_screen(like, priors, seed=1, need="candidate", min_dlnz=3.0):
    """pandora.detect for a screening rerun, repeated once at RETRY_RECALL (another seed) when the result would
    reject: need="candidate" requires a candidate, and "dlnz" tests min_dlnz. When repeated, report the
    higher-budget estimate, including when it lowers the evidence.

    With SEED_MEDIAN, a result within MEDIAN_MARGIN of the threshold (after the retry, if one ran) is replaced by
    the median of MEDIAN_RUNS runs at MEDIAN_RECALL; the retry counts as the first of them. The returned dict then
    has dlnz_runs (every ln B of those runs) and median_of (their number)."""
    import pandoramoon as pandora
    if MISSION == "jwst":  # a single transit cannot pass the jackknife: its signals are judged by ln B
        def _detect(*a, **k):
            return single_epoch(pandora.detect(*a, **k))
    else:
        _detect = pandora.detect
    det = _detect(like, priors, recall=0.95, threads=1, seed=seed)
    thr = min_dlnz if need == "dlnz" else float(det["settings"]["threshold"])
    ok = det["candidate"] if need == "candidate" else det["dlnz"] >= min_dlnz
    det["retried"] = False
    if ok and not (SEED_MEDIAN and det["dlnz"] < thr + MEDIAN_MARGIN):
        return det
    runs = []
    if not ok:
        det = _detect(like, priors, recall=RETRY_RECALL, threads=1, seed=seed + 100)
        det["retried"] = True
        runs.append(det)
    if not SEED_MEDIAN or abs(det["dlnz"] - thr) >= MEDIAN_MARGIN:
        return det
    # seeds far apart: detect() gives its planet run `seed` and its moon runs seed + 7 + 101 j (j < 6 at 0.999)
    k = 0
    while len(runs) < MEDIAN_RUNS:
        k += 1
        runs.append(_detect(like, priors, recall=MEDIAN_RECALL, threads=1, seed=seed + 100 + 1000 * k))
    runs.sort(key=lambda d: d["dlnz"])
    med = runs[len(runs) // 2]
    med["retried"] = True
    med["dlnz_runs"] = [float(d["dlnz"]) for d in runs]
    med["median_of"] = len(runs)
    return med


def single_epoch(det):
    """JWST run: Pandora's epoch jackknife needs two transits, so with a single transit in the light curve its
    'candidate' is ln B above the threshold (as the signal selection does for one- and two-transit planets); such
    signals are told apart later only as untestable (no refit without their strongest transit)."""
    if len(det["jackknife"].get("epochs", [])) < 2:
        det["candidate"] = bool(det["interesting"])
        det["single_epoch"] = True
    return det


def planet_priors(p, g, t, wide=False):
    """Pandora's priors with a measured catalog mass or a continuous estimate from the fitted radius.
    wide=True: the planet priors widened (WIDE_PRIORS)."""
    import pandoramoon as pandora
    from pandoramoon.search import _PRI
    Rs, Ms = p.rs * R_SUN, p.ms * M_SUN
    if p.mp_source == "catalog(NEA)" and pd.notna(p.mp_me) and 0 < p.mp_me < np.inf:
        Mp = p.mp_me * M_EARTH
    else:
        Mp = float(mass_from_radius(g["k"] * Rs / R_EARTH)) * M_EARTH
    if not np.isfinite(Mp) or Mp <= 0:
        raise ValueError("planet mass prior requires a valid catalog mass or fitted radius")
    T0ref = g["T0"] + np.round((np.median(t) - g["T0"]) / g["P"]) * g["P"]
    P_err = g["P_err"] if np.isfinite(g["P_err"]) and g["P_err"] > 0 else 1e-4 * g["P"]
    kw = dict(t0_bary=T0ref, per_bary=g["P"], r_planet=g["k"], per_bary_err=P_err, R_star=Rs, M_star=Ms, M_planet=Mp)
    if not (wide or FORCE_WIDE):
        return pandora.default_priors(**kw), Mp, T0ref
    old = {k: _PRI[k] for k in WIDE_PRIORS}
    try:
        _PRI.update(WIDE_PRIORS)
        priors = pandora.default_priors(**kw, t0_halfwidth=max(0.2, 0.25 * float(g["T14"])))
    finally:
        _PRI.update(old)
    return priors, Mp, T0ref


def prep_kw_for(p, g, priors, prep_kw=None):
    """Keyword arguments for pandora.prepare_lightcurve: the given ones plus fit windows sized with the star's own
    mass. Pandora 2.1 computes the moon prior's reach (how far from the planet a moon may transit) for a solar-mass
    star, so its windows are 26 % too narrow around a 0.5 M_sun star and 49 % around a 0.3 M_sun star; this is
    Pandora's default rule (the larger of (mask / 2 + 1) T14 and reach + reach_margin T14) with the right mass."""
    import pandoramoon as pandora
    from pandoramoon.search import _PREP
    kw = dict(prep_kw or {})
    if kw.get("fit_halfwidth") is None:
        mask = float(kw.get("mask") or _PREP["mask"])
        reach = pandora.moon_reach(per_bary=g["P"], priors=priors, M_star=float(p.ms) * M_SUN)
        kw["fit_halfwidth"] = max((0.5 * mask + 1.0) * g["T14"],
                                  reach + float(_PREP.get("reach_margin", 1.0)) * g["T14"])
    return kw


def moon_room(p, g, Mp):
    """Hill crossing time and the stable / Roche moon distances in time units [d].

    Hill radius from Kepler's law; the planet's speed across the star from the transit (a/R* of a
    circular fit), which absorbs eccentricity: t_H = R_H / v_transit. A moon is stable inside 0.49 R_H
    and must stay outside ~2.5 planet radii (Roche limit)."""
    Rs, Ms = p.rs * R_SUN, p.ms * M_SUN
    a_ratio = float(np.clip(semi_major_axis(g["P"], p.ms) / (g["aR"] * Rs), 0.5, 2.0))
    tH = hill_time(g["P"], Mp / M_EARTH, Ms / M_SUN) * a_ratio
    # planet radius for the Roche limit: no more than twice sqrt(depth), in case the fit went grazing
    k = min(g["k"], 2 * np.sqrt(g["depth"])) if g.get("depth", 0) > 0 else g["k"]
    tau_roche = 2.5 * k * g["P"] / (2 * np.pi * g["aR"])
    return a_ratio, tH, HILL_STABLE_FRACTION * tH, tau_roche


def window_errors(lcp, cad, sector):
    """Flux errors of the fit-window points. Single-cadence stars keep Pandora's estimate; stars
    observed at several cadences get a robust per-sector scatter times Pandora's red-noise factor
    (Pandora's point-to-point estimate only sees the shortest cadence)."""
    err = lcp["flux_err"]
    if len(np.unique(cad)) < 2 or MISSION == "jwst":  # JWST: per-visit noise from jwst.prepare_lightcurve
        return err
    win, fa = lcp["in_window"], lcp["flat"]
    sw = sector[win]
    sig = np.full(len(err), np.nan)
    for s in np.unique(sw):
        far = (sector == s) & ~win & np.isfinite(fa)
        ref = far if far.sum() > 50 else (sector == s) & np.isfinite(fa)
        sig[sw == s] = robust_sigma(fa[ref])
    out = sig * lcp["beta"]
    return np.where(np.isfinite(out) & (out > 0), out, err)


def planet_likelihood(lcp, cad, sector, P, sel=None, depth_tau=None):
    """Pandora likelihood of the fit windows; exposures of 10 min or longer are integrated over 5
    sub-exposures (Pandora: needed for unbiased Bayes factors on long-cadence data).
    sel: optional mask over the window points (e.g. to drop transits).
    depth_tau: {group label: prior width} -> a free depth factor per (sector, cadence) group in both models,
    integrated out (depthfit.py; labels from depthfit.group_label)."""
    import pandoramoon as pandora
    t, f, err, cw = lcp["time"], lcp["flux"], window_errors(lcp, cad, sector), cad[lcp["in_window"]]
    sw = sector[lcp["in_window"]]
    if sel is not None:
        t, f, err, cw, sw = t[sel], f[sel], err[sel], cw[sel], sw[sel]
    k = 5 if cw.max() >= 600 else 1
    if k > 1:
        off = (np.arange(k) + 0.5 - k / 2) / k
        t = (t[:, None] + off[None, :] * (cw[:, None] / 86400)).ravel()
    if depth_tau is not None:
        from . import depthfit
        return depthfit.likelihood(t, f, err, P, k, depthfit.group_label(sw, cw), depth_tau)
    return pandora.Likelihood(t, f, err, epoch_distance=P, supersampling_factor=k)


def analyse_planet(p, g, lcd, keep, others_note, prep_kw=None, seed=1, pandora_only=False,
                   skip_no_room=True, wide_priors=False, depth_tau=None):
    """Full per-planet analysis.

    pandora_only=True: only detrend + Pandora detect (vetting variants).
    depth_tau: a depth factor per (sector, cadence) group in both of Pandora's models (planet_likelihood).
    skip_no_room=True: planets whose Hill-stable zone reaches no further than ~1.5 Roche radii cannot keep
    a moon large enough for TESS; the moon tests are skipped for them (in the first run, vetting rejected
    every signal on such planets)."""
    import pandoramoon as pandora

    t, flux, cad, sector = lcd.time[keep], lcd.flux[keep], lcd.cadence_s[keep], lcd.sector[keep]
    out = dict(status="ok")
    priors, Mp, T0ref = planet_priors(p, g, t, wide=wide_priors)
    out["mp_used_me"] = Mp / M_EARTH
    a_ratio, tH, tau_max, tau_roche = moon_room(p, g, Mp)
    cad_d = float(np.median(cad)) / 86400
    tau_min = max(tau_roche, 2 * cad_d)
    out.update(a_kepler_over_a_transit=a_ratio, t_hill_d=tH, tau_max_d=tau_max, tau_min_d=tau_min,
               tau_roche_d=tau_roche)
    no_room = not tau_max > 1.5 * tau_roche
    if no_room and skip_no_room and not pandora_only:
        intr = np.abs(tr.phase(t, g["T0"], g["P"])) < 0.5 * g["T14"]
        out["n_epochs"] = int(len(np.unique(np.round((t[intr] - g["T0"]) / g["P"]))))
        out["moon_tests_skipped"] = "no room for a long-lived moon (Hill-stable zone ~ Roche limit)"
        out["ose_skipped"] = "stable zone inside Roche limit"
        return out, None, None, None
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lcp = pandora.prepare_lightcurve(t, flux, t0=T0ref, period=g["P"], duration=g["T14"], priors=priors,
                                         **prep_kw_for(p, g, priors, prep_kw))
    if len(lcp["time_all"]) != len(t):
        raise RuntimeError("prepare_lightcurve changed the time array")
    if pandora_only:  # a screening rerun
        det = detect_screen(planet_likelihood(lcp, cad, sector, g["P"], depth_tau=depth_tau), priors, seed=seed)
        return dict(dlnz=det["dlnz"], candidate=det["candidate"], jk_passed=det["jackknife"]["passed"],
                    beta=lcp["beta"], warnings=det["warnings"], dlnz_runs=det.get("dlnz_runs")), lcp, det, priors
    cad_win = cad[lcp["in_window"]]
    out.update(beta=lcp["beta"], sigma_ppm=1e6 * lcp["sigma"], noise=lcp["noise"],
               moon_reach_d=lcp["moon_reach"], fit_halfwidth_d=lcp["settings"]["fit_halfwidth"],
               prep_warnings=len(lcp["warnings"]), n_cadences=int(len(np.unique(cad))),
               max_cadence_s=float(cad.max()))
    tw, fw, ew = lcp["time"], lcp["flux"], window_errors(lcp, cad, sector)
    # epochs that actually have in-transit data
    intr = np.abs(tr.phase(tw, g["T0"], g["P"])) < 0.5 * g["T14"]
    epochs_tr = np.unique(np.round((tw[intr] - g["T0"]) / g["P"]).astype(int))
    out["n_epochs"] = int(len(epochs_tr))
    if len(epochs_tr) < MIN_TRANSITS:
        out["status"] = "few_transits"
        return out, None, None, None

    # Per-transit fits
    half_pt = min(0.5 * g["T14"] + max(g["T14"], tr.MIN_BASELINE_D), lcp["settings"]["fit_halfwidth"])
    rows = tr.fit_all_transits(tw, fw, ew, cad_win, g, epochs_tr, half_pt)
    good = [r for r in rows if r.get("good")]
    st = ttv.stats(good)
    out.update(st)

    # Stacked moon-wing test
    o = None
    if no_room:
        out["ose_skipped"] = "stable zone inside Roche limit"
    elif tau_max > 1.5 * tau_min:
        if "T0_lin" in st:
            pred = {r["epoch"]: st["T0_lin"] + r["epoch"] * st["P_lin"] for r in rows}
        else:
            pred = {r["epoch"]: r["Tc_pred"] for r in rows}
        centres = np.array([r["Tc"] if r.get("good") else pred[r["epoch"]] for r in rows])
        ta, fa = lcp["time_all"], lcp["flat"]
        cadence_days = cad / 86400
        in_tr = np.abs(tr.phase(ta, g["T0"], g["P"])) < 0.5 * g["T14"] + 2 * cadence_days
        sig = sector_sigma(sector, fa, in_tr)
        w = np.where(np.isfinite(sig) & (sig > 0), 1 / sig**2, 0)
        o = ose.run(ta, fa, w, centres, g["P"], g["T14"], tau_min, tau_max, cadence_days)
        if o is not None:
            out.update({k: v for k, v in o.items() if k not in ("profile", "ctrl")})
    else:
        out["ose_skipped"] = "moon zone narrower than the cadence"

    # Pandora first look: planet+moon vs planet-only
    like = planet_likelihood(lcp, cad, sector, g["P"], depth_tau=depth_tau)
    try:
        det = pandora.detect(like, priors, recall=0.95, threads=1, seed=seed)
    except (IndexError, RuntimeError, ValueError) as e:
        # Raised when (almost) no moon of the prior box is physical: the closest possible orbit
        # (contact) is already beyond the Hill-stable period, so the planet cannot keep a moon.
        out["det_skipped"] = f"{type(e).__name__}: {str(e)[:80]}"
        extra = dict(lcp_settings=lcp["settings"], prep_warnings=lcp["warnings"], others=others_note)
        return out, rows, o, extra
    jk = det["jackknife"]
    out.update(dlnz=det["dlnz"], dlnz_err=det["dlnz_err"], det_interesting=det["interesting"],
               det_candidate=det["candidate"], jk_passed=jk["passed"], jk_top_share=jk["top_share"],
               jk_dchi2=jk["dchi2"], jk_dchi2_wo_top=jk["dchi2_without_top"], det_warnings=len(det["warnings"]),
               det_cpu_s=det["cpu"])
    for kname, v in det["moon"].items():
        out[f"moon_{kname.replace('/', '_over_')}_med"] = v[0]
    if GAUNTLET == "v2" and det["best"].get("moon") and det["best"].get("planet"):
        # v2: measured vs expected Delta chi^2 per transit and per season / sector, and the static-bump fit, at the
        # two best fits (gauntlet2.py; used in place of Pandora's epoch jackknife by rank.select)
        try:
            out.update(gauntlet2.consistency(like, det["best"]["moon"], det["best"]["planet"],
                                             gauntlet2.group_of(sector[lcp["in_window"]])))
            out.update(gauntlet2.static_bump(like, det["best"]["planet"], det["best"]["moon"],
                                             float(lcp["settings"]["fit_halfwidth"]), float(g["T14"])))
        except (IndexError, ValueError) as e:
            out["cons_error"] = f"{type(e).__name__}: {e}"
    extra = dict(lcp_settings=lcp["settings"], prep_warnings=lcp["warnings"], det_warnings=det["warnings"],
                 det_best=det["best"], jackknife=jk, others=others_note)
    return out, rows, o, extra


# ------------------------------------------------------------------------------------- per star

def star_setup(tic, inject=None):
    """Load a star's light curve, make a first detrending with all known transits masked, and fit
    every planet's ephemeris and transit shape on it. Data products whose transit depth disagrees
    are then put on one depth (dilution.correct) and the first pass is repeated."""
    pl = _G["planets"][_G["planets"].tic == tic]
    lcd = lcmod.load(tic, _G["manifest"])
    if lcd is None or pl.empty:
        return None
    if inject is not None:
        fac = inject(lcd.time, lcd.cadence_s)
        lcd.flux = lcd.flux * fac
        if lcd.sap is not None:  # the SAP rerun must see the injected moon too
            lcd.sap = lcd.sap * fac
    durs = {p.pid: catalog_duration(p) for p in pl.itertuples()}
    flat0, sig0, ok0, fits = first_pass(lcd, pl, durs)
    if MISSION == "jwst":  # one transit shape across instrument modes, in place of the products' depth correction
        lcd2, dil = _jwst.mode_correct(lcd, flat0, sig0, ok0, fits, pl)
    else:
        lcd2, dil = dilution.correct(lcd, flat0, sig0, ok0, fits, pl)
    if dil["dil_applied"]:
        lcd = lcd2
        flat0, sig0, ok0, fits = first_pass(lcd, pl, durs)
    return dict(lcd=lcd, pl=pl, durs=durs, flat0=flat0, sig0=sig0, ok0=ok0, fits=fits, dil=dil)


def first_pass_trend(lcd, pl, durs, clip_run_max_s=None):
    """The first detrending (biweight, all known transits masked) and its cadence rejection ok0: cadences more than
    5 sigma above the trend, except runs of them lasting longer than clip_run_max_s (see config.CLIP_RUN_MAX_S)."""
    from wotan import flatten

    if MISSION == "jwst":
        return _jwst.first_pass_trend(lcd, pl, durs, clip_run_max_s)
    t = lcd.time
    mask = np.zeros(len(t), bool)
    for p in pl.itertuples():
        sp = min(p.sigma_t_pred_hr / 24, 1.0) if np.isfinite(p.sigma_t_pred_hr) else 0.1
        hw = 0.75 * durs[p.pid] + 2 * sp
        if hw < 0.25 * p.period:
            mask |= np.abs(tr.phase(t, p.t0, p.period)) < hw
    wl = max(3 * max(durs.values()), 0.5)
    flat0 = flatten(t, lcd.flux, method="biweight", window_length=wl, mask=mask, break_tolerance=0.5)
    sig0 = sector_sigma(lcd.sector, flat0, mask)
    ok0 = np.isfinite(flat0) & np.isfinite(sig0) & (sig0 > 0) & (flat0 < 1 + 5 * np.nan_to_num(sig0, nan=1))
    if clip_run_max_s is not None:
        ok0 = ok0 | long_runs(t, lcd.cadence_s, flat0, sig0, clip_run_max_s)
    return flat0, sig0, ok0


def first_pass(lcd, pl, durs):
    flat0, sig0, ok0 = first_pass_trend(lcd, pl, durs, CLIP_RUN_MAX_S)
    fits = fit_planets(lcd, pl, durs, flat0, sig0, ok0)
    if MISSION == "jwst":
        # JWST visits are a few transit durations long, and transits can arrive tens of minutes off the linear
        # ephemeris (TTVs, catalog drift): mask every transit where it was measured, detrend and fit again
        mask, tc_meas = _jwst.measured_mask(lcd, pl, durs, flat0, sig0, ok0, fits)
        flat0, sig0, ok0 = _jwst.first_pass_trend(lcd, pl, durs, CLIP_RUN_MAX_S, mask=mask)
        fits = fit_planets(lcd, pl, durs, flat0, sig0, ok0)
        for pid, (g, _) in fits.items():
            if g is not None:
                g["tc_meas"] = tc_meas.get(pid, [])
    return flat0, sig0, ok0, fits


def fit_planets(lcd, pl, durs, flat0, sig0, ok0):
    t = lcd.time
    span = t.max() - t.min()
    # Transit windows of planets whose catalog ephemeris is precise: kept out of the siblings'
    # ephemeris searches so that a poorly known planet cannot lock onto a sibling's transits.
    precise = {}
    for q in pl.itertuples():
        sq = q.sigma_t_pred_hr / 24 if np.isfinite(q.sigma_t_pred_hr) else 0.1
        hw = 0.75 * durs[q.pid] + 2 * sq
        if 3 * sq < 0.5 * durs[q.pid] and hw < 0.25 * q.period:
            precise[q.pid] = np.abs(tr.phase(t, q.t0, q.period)) < hw
    fits = {}
    for p in pl.itertuples():
        excl = np.zeros(len(t), bool)
        for qid, m in precise.items():
            if qid != p.pid:
                excl |= m
        try:
            fits[p.pid] = fit_planet(p, t, flat0, sig0, lcd.cadence_s, ok0 & ~excl, span, durs[p.pid])
        except Exception as e:  # noqa: BLE001 - record and continue with the other planets
            fits[p.pid] = (None, f"error: {type(e).__name__}: {e}")
    mark_duplicates(pl, fits)
    return fits


def mark_duplicates(pl, fits):
    """Two fitted planets of one star whose transits coincide (same or integer-ratio period, same
    phase) are one signal: keep the one with the better catalog ephemeris."""
    sig = dict(zip(pl.pid, pl.sigma_t_pred_hr.fillna(1e9)))
    ok = [pid for pid, (g, w) in fits.items() if w == "ok"]
    for i, a in enumerate(ok):
        for b in ok[i + 1:]:
            if fits[a][1] != "ok" or fits[b][1] != "ok":
                continue
            ga, gb = fits[a][0], fits[b][0]
            lo, hi = sorted([(ga["P"], ga), (gb["P"], gb)], key=lambda x: x[0])
            ratio = hi[0] / lo[0]
            if abs(ratio - round(ratio)) > 0.002 * round(ratio):
                continue
            if abs(tr.phase(hi[1]["T0"], lo[1]["T0"], lo[0])) < 0.5 * max(ga["T14"], gb["T14"]):
                worse = a if sig[a] > sig[b] else b
                fits[worse] = (fits[worse][0], f"duplicate_of:{b if worse == a else a}")


def planet_keep(pid, st):
    """Cadences to use for one planet: the other planets' transits removed (fitted ephemeris when
    available, else the catalog one with a margin for its uncertainty)."""
    t = st["lcd"].time
    keep = st["ok0"].copy()
    note = []
    for q in st["pl"].itertuples():
        if q.pid == pid:
            continue
        gq, wq = st["fits"][q.pid]
        if wq.startswith("duplicate_of"):
            continue  # same signal as a planet we keep; masking it would remove that planet's transits
        if gq is not None and wq == "ok":
            keep &= np.abs(tr.phase(t, gq["T0"], gq["P"])) > 0.75 * gq["T14"] + 0.02
            for tc in gq.get("tc_meas", []):  # JWST: also where each transit was measured (TTVs)
                keep &= np.abs(t - tc) > 0.75 * gq["T14"] + 0.01
            note.append(f"{q.pid}:fit")
        else:
            sp = min(q.sigma_t_pred_hr / 24, 1.0) if np.isfinite(q.sigma_t_pred_hr) else 0.1
            hw = 0.75 * st["durs"][q.pid] + 2 * sp + 0.02
            if hw < 0.25 * q.period:
                keep &= np.abs(tr.phase(t, q.t0, q.period)) > hw
                note.append(f"{q.pid}:catalog")
    return keep, note


def analyse_star(tic, only=None, inject=None, save=True):
    """Analyse all planets of one star.

    only: analyse just these planet ids (the others are still fitted, to mask their transits).
    inject: callable(time, cadence_s) -> flux factor, multiplied into the light curve first (injection tests).
    save: write per-planet products to results/search/.
    """
    planets = _G["planets"]
    pl = planets[planets.tic == tic]
    st = star_setup(tic, inject=inject)
    if st is None:
        return [dict(pid=p.pid, tic=tic, status="no_data") for p in pl.itertuples()]
    lcd, pl, durs, ok0, fits = st["lcd"], st["pl"], st["durs"], st["ok0"], st["fits"]
    t = lcd.time
    results = []
    for p in pl.itertuples():
        if only is not None and p.pid not in only:
            continue
        g, why = fits[p.pid]
        row = dict(pid=p.pid, tic=tic, toi=p.toi, pl_name=p.pl_name, disp=p.disp, tmag=p.tmag,
                   period_cat=p.period, rp_re=p.rp_re, rs=p.rs, ms=p.ms, teff=p.teff, mp_cat_me=p.mp_me,
                   mp_source=p.mp_source, n_planets_star=p.n_planets_star, ecl_lat=p.ecl_lat,
                   priority=priority(p), n_sectors=int(len(np.unique(lcd.sector))),
                   # share of full-frame-image points (TESS cadences above 150 s); Kepler has none
                   frac_qlp=float(np.mean(lcd.cadence_s > 150)) if MISSION == "tess" else 0.0,
                   crowdsap_min=float(np.nanmin(list(lcd.meta["crowdsap"].values()) or [np.nan])),
                   status=why, **st["dil"])
        if g is not None:
            row.update({f"g_{k}": v for k, v in g.items()})
        if why != "ok":
            results.append(row)
            continue
        keep, note = planet_keep(p.pid, st)
        try:
            out, rows, o, extra = analyse_planet(p, g, lcd, keep, note)
            row.update(out)
            if save:
                save_products(p.pid, row, rows, o, extra)
        except Exception as e:  # noqa: BLE001
            row["status"] = f"error: {type(e).__name__}: {e}"
            row["traceback"] = traceback.format_exc()[-2000:]
        results.append(row)
    return results


def _jsonable(x):
    if isinstance(x, dict):
        return {str(k): _jsonable(v) for k, v in x.items()}
    if isinstance(x, (list, tuple)):
        return [_jsonable(v) for v in x]
    if isinstance(x, (np.floating, np.integer, np.bool_)):
        return x.item()
    if isinstance(x, np.ndarray):
        return x.tolist()
    return x


def save_products(pid, row, rows, o, extra):
    d = OUT / safe_name(pid)
    d.mkdir(parents=True, exist_ok=True)
    (d / "summary.json").write_text(json.dumps(_jsonable(dict(row=row, extra=extra)), indent=1, default=str))
    if rows:
        pd.DataFrame(rows).to_csv(d / "transits.csv", index=False)
    if o is not None:
        np.savez(d / "ose.npz", ctrl=o["ctrl"], **{f"profile_{k}": v for k, v in o["profile"].items()})


# ------------------------------------------------------------------------------------- driver

def _init():
    for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"]:
        os.environ[v] = "1"
    warnings.filterwarnings("ignore")
    _G["planets"] = pd.read_csv(RESULTS / "planets.csv")
    _G["manifest"] = lcmod.load_manifest()


def analyse_star_safe(tic):
    try:
        return analyse_star(tic)
    except Exception as e:  # noqa: BLE001
        return [dict(tic=tic, pid="?", status=f"error: {type(e).__name__}: {e}",
                     traceback=traceback.format_exc()[-2000:])]


def warmup():
    """Compile Pandora's numba functions once (they are cached on disk for the workers)."""
    import pandoramoon as pandora
    rng = np.random.default_rng(0)
    t = np.arange(0, 30, 2 / 1440)
    f = 1 + 3e-4 * rng.standard_normal(t.size)
    f[np.abs(tr.phase(t, 5.0, 10.0)) < 0.1] -= 0.005
    pr = pandora.default_priors(t0_bary=15.0, per_bary=10.0, r_planet=0.07, M_planet=1e26)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lcp = pandora.prepare_lightcurve(t, f, t0=15.0, period=10.0, duration=0.2, priors=pr)
    like = pandora.Likelihood(lcp["time"], lcp["flux"], lcp["flux_err"], epoch_distance=10.0)
    pandora.detect(like, pr, threads=1)


def complete_tics():
    """Stars whose manifest files are all on disk."""
    man = lcmod.load_manifest()
    from .config import DATA
    man["on_disk"] = [lcmod.file_ok(DATA / p) for p in man.path]
    done = man.groupby("tic").on_disk.all()
    return sorted(done[done].index.astype(int))


def run_all(workers=14, tics=None, out_name="search_results.csv", resume=False):
    _init()
    OUT.mkdir(parents=True, exist_ok=True)
    tics = complete_tics() if tics is None else tics
    path = RESULTS / out_name
    rows = []
    if resume and path.exists():
        old = pd.read_csv(path, low_memory=False)
        expected = _G["planets"].groupby("tic").pid.agg(set)
        done = {tic for tic, group in old.groupby("tic")
                if tic in expected and set(group.pid) == expected[tic] and group.pid.is_unique
                and not group.status.str.startswith("error").any()}
        rows = old[old.tic.isin(done)].to_dict("records")
        tics = [tic for tic in tics if tic not in done]
        print(f"Resuming from {len(done)} complete stars", flush=True)
    if len(tics) == 0:
        return pd.DataFrame(rows)
    t0 = time.time()
    warmup()
    print(f"warm-up {time.time() - t0:.0f}s; {len(tics)} stars", flush=True)
    done = 0
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        futs = [ex.submit(analyse_star_safe, int(tic)) for tic in tics]
        for fut in as_completed(futs):
            rows.extend(fut.result())
            done += 1
            if done % 100 == 0 or done == len(tics):
                print(f"{done}/{len(tics)} stars  {(time.time() - t0) / 60:.1f} min", flush=True)
                tmp = path.with_suffix(".tmp")
                pd.DataFrame(rows).to_csv(tmp, index=False)
                tmp.replace(path)
    df = pd.DataFrame(rows)
    print(df.status.str.split(":").str[0].value_counts().to_string())
    return df


if __name__ == "__main__":
    import sys
    if len(sys.argv) > 1:
        run_all(workers=int(sys.argv[1]), tics=[int(x) for x in sys.argv[2:]] or None)
    else:
        run_all()


def merge_parts():
    """Combine the search runs: later parts replace earlier rows for the stars they reran."""
    parts = [("search_part1.csv", "search_part1_tics.json"), ("search_part2.csv", "search_part2_tics.json"),
             ("search_part3.csv", "search_part3_tics.json")]
    df = None
    for csv, tics in parts:
        if not (RESULTS / csv).exists():
            continue
        new = pd.read_csv(RESULTS / csv)
        rerun = set(json.loads((RESULTS / tics).read_text()))
        df = new if df is None else pd.concat([df[~df.tic.isin(rerun)], new], ignore_index=True)
    # the catalog used for this run listed TOI-216.02 twice (TOI and archive entries); keep IDs unique
    dup = df.pid.duplicated(keep="first")
    df.loc[dup, "pid"] = df.loc[dup, "pid"] + " (NEA)"
    df.to_csv(RESULTS / "search_results.csv", index=False)
    return df


def run_streaming(workers=14, min_batch=150, poll_s=120):
    """Search stars as their downloads complete (the download queue is ordered star by star).

    Each batch is written to search_wave<k>.csv with its star list; merge with merge_waves().
    Ends once the downloader has finished (no 'pending' rows left in the run's manifest) and every star
    with at least one usable file has been searched."""
    from .config import DATA, MANIFEST
    done = set()
    for f in RESULTS.glob("search_wave*_tics.json"):
        done |= set(json.loads(f.read_text()))
    k = len(list(RESULTS.glob("search_wave*_tics.json")))
    while True:
        man = pd.read_csv(MANIFEST)
        finished = not (man.status == "pending").any()
        on_disk = np.array([lcmod.file_ok(DATA / p) for p in man.path])
        complete = set(man[on_disk].groupby("tic").size().index) - set(man[~on_disk].tic)
        if finished:  # stars with some failed files still get searched on what they have
            complete = set(man[on_disk].tic)
        todo = sorted(int(t) for t in complete - done)
        if todo and (len(todo) >= min_batch or finished):
            k += 1
            (RESULTS / f"search_wave{k}_tics.json").write_text(json.dumps(todo))
            print(f"wave {k}: {len(todo)} stars (download finished: {finished})", flush=True)
            run_all(workers=workers, tics=todo, out_name=f"search_wave{k}.csv")
            done |= set(todo)
        elif finished:
            print(f"all done: {len(done)} stars in {k} waves", flush=True)
            return
        else:
            time.sleep(poll_s)


def _ffi_cadence(product, sector):
    if product == "SPOC-2min":
        return 120
    return 1800 if sector <= 26 else 600 if sector <= 55 else 200


def _dil_check(tic):
    try:
        st = star_setup(int(tic))
        return dict(tic=int(tic), **(st["dil"] if st else {}))
    except Exception as e:  # noqa: BLE001
        return dict(tic=int(tic), dil_error=f"{type(e).__name__}: {e}")


def dilution_check(workers=14, tics=None):
    """Depth check only (first pass + dilution.correct) for stars searched before the correction existed
    (default: rows without dil_checked) that were observed in two or more (product, cadence) groups.
    Results are added to dilution_check.csv."""
    if tics is None:
        waves = sorted(RESULTS.glob("search_wave*.csv"), key=lambda p: int(re.findall(r"\d+", p.stem)[0]))
        old = pd.concat([pd.read_csv(f, low_memory=False) for f in waves], ignore_index=True)
        flag = old.get("dil_checked", pd.Series(False, index=old.index)).fillna(False).astype(bool)
        tics = set(old.tic) - set(old.tic[flag])
    man = lcmod.load_manifest()
    man["group"] = [f"{p}/{_ffi_cadence(p, s)}" for p, s in zip(man["product"], man.sector)]
    multi = set(man.groupby("tic").group.nunique().loc[lambda s: s > 1].index)
    path = RESULTS / "dilution_check.csv"
    prev = pd.read_csv(path) if path.exists() else pd.DataFrame(columns=["tic"])
    seen = set(prev.tic)
    todo = sorted(int(t) for t in tics if t in multi and t not in seen)
    print(f"depth check: {len(todo)} stars", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        res = pd.DataFrame(list(ex.map(_dil_check, todo, chunksize=4)))
    res = pd.concat([prev, res], ignore_index=True) if len(prev) else res
    res.to_csv(path, index=False)
    print(f"depth check done in {(time.time() - t0) / 60:.1f} min", flush=True)
    return res


def dilution_recheck(workers=14):
    """Stars searched before the depth correction existed: depth check (skipping stars already in
    dilution_check.csv), then the stars that need a correction are searched again, as one more wave.
    Run after run_streaming has finished."""
    res = dilution_check(workers)
    applied = res["dil_applied"].fillna(False).astype(bool) if "dil_applied" in res else res.tic < 0
    redo = sorted(int(t) for t in res.tic[applied])
    n_err = int(res["dil_error"].notna().sum()) if "dil_error" in res else 0
    print(f"{len(redo)} stars need the correction ({n_err} checks failed); searching them again", flush=True)
    if redo:
        k = len(list(RESULTS.glob("search_wave*_tics.json"))) + 1
        (RESULTS / f"search_wave{k}_tics.json").write_text(json.dumps(redo))
        run_all(workers=workers, tics=redo, out_name=f"search_wave{k}.csv")
    return res


def merge_waves():
    """Combine the streaming batches; a star searched again in a later wave replaces its earlier rows.
    Rows of stars searched before the depth correction get the recheck's result (dilution_check.csv)."""
    df = None
    k = 1
    while (RESULTS / f"search_wave{k}.csv").exists():
        new = pd.read_csv(RESULTS / f"search_wave{k}.csv", low_memory=False)
        tics = set(json.loads((RESULTS / f"search_wave{k}_tics.json").read_text()))
        df = new if df is None else pd.concat([df[~df.tic.isin(tics)], new], ignore_index=True)
        k += 1
    chk = RESULTS / "dilution_check.csv"
    if chk.exists():
        c = pd.read_csv(chk).set_index("tic")
        miss = ~df.get("dil_checked", pd.Series(False, index=df.index)).fillna(False).astype(bool)
        for col in c.columns:
            if col not in df:
                df[col] = np.nan
            df.loc[miss, col] = df.loc[miss, "tic"].map(c[col])
    dup = df.pid.duplicated(keep="first")
    df.loc[dup, "pid"] = df.loc[dup, "pid"] + " (dup)"
    df.to_csv(RESULTS / "search_results.csv", index=False)
    return df
