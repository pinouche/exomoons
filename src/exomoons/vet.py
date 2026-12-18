"""Vetting of candidate moon signals, and full Bayesian fits for the survivors.

Checks per candidate:
  - centroid (column/row) and background shifts in transit and in the moon-wing region, against
    control windows (a dip that moves the centroid or tracks the background is not on the target);
  - momentum dumps inside the transit windows, especially the one carrying most of Pandora's signal;
  - robustness of Pandora's Bayes factor to the detrending window (3, 4, 6 x T14) and sampler seed,
    whether it survives refits without the one or two transits that carry most of it, and whether a
    massless moon still finds it once every transit is moved onto the linear ephemeris (evidence from
    the moon's own transits, not from changes in the planet's transit times, durations or shape);
  - known companions (planet-planet TTVs), dilution by neighbours (CROWDSAP), reliance on full-frame-image
    data, stellar variability, and Pandora's own warnings (e.g. planet parameters pinned at a prior edge).
The quick checks (vet_base) and each Pandora rerun (vet_pandora_part) are separate functions so that
rank.vet_all can run them as separate jobs; vet_one runs them all in one process.
"""
import json
import warnings

import numpy as np
import pandas as pd

from . import search
from . import transit as tr
from .config import GAUNTLET, MISSION, RESULTS

VET = RESULTS / "vetting"


def _detrend_aux(t, y, sector, mask, window):
    from wotan import flatten
    out = np.full(len(y), np.nan)
    for s in np.unique(sector):
        m = (sector == s) & np.isfinite(y)
        if m.sum() < 100:
            continue
        off = np.nanmedian(y[m])
        _, trend = flatten(t[m], y[m] - off + 1000.0, method="biweight", window_length=window,
                           return_trend=True, mask=mask[m], break_tolerance=0.5)
        out[m] = y[m] - off + 1000.0 - trend
    return out


def aux_follow(t, y, f, centres, T14, x_wing, x_max, P):
    """z-score (vs control windows, as aux_test) of the slope of an auxiliary series (centroid) against the flux in
    the moon zone (the wing, outside the planet's transit): the flux-weighted centroid test of the Kepler pipeline
    (Bryson et al. 2013) applied to the wing. A dip on the target star dims it without moving the light-weighted
    centroid much; a dip on a neighbour moves the centroid in proportion to the dip. A centroid that wanders in the
    moon zone without following the flux is not evidence against a moon there."""
    hd = 0.5 * T14

    def slope(cs):
        xs, ys = [], []
        for c in cs:
            lo, hi = np.searchsorted(t, [c - x_wing, c + x_wing])
            x, v, w = t[lo:hi] - c, y[lo:hi], f[lo:hi]
            ok = np.isfinite(v) & np.isfinite(w) & (np.abs(x) > hd)
            xs.append(w[ok]), ys.append(v[ok])
        xs, ys = (np.concatenate(a) if a else np.array([]) for a in (xs, ys))
        if len(xs) < 20 or np.std(xs) == 0:
            return np.nan
        return float(np.polyfit(xs - xs.mean(), ys - ys.mean(), 1)[0])

    b = slope(centres)
    shifts = np.arange(2 * x_max, 0.5 * P, 0.5 * x_max)
    ctrl = np.array([slope(centres + sh) for sh in np.concatenate([shifts, -shifts])])
    ctrl = ctrl[np.isfinite(ctrl)]
    return float((b - ctrl.mean()) / ctrl.std()) if len(ctrl) >= 5 and ctrl.std() > 0 and np.isfinite(b) else np.nan


def aux_test(t, y, centres, T14, x_wing, x_max, P):
    """z-scores (vs control windows) of the in-transit and wing levels of an auxiliary series."""
    hd = 0.5 * T14

    def level(cs):
        ins, wings, base = [], [], []
        for c in cs:
            lo, hi = np.searchsorted(t, [c - x_max, c + x_max])
            x, v = t[lo:hi] - c, y[lo:hi]
            ok = np.isfinite(v)
            x, v = x[ok], v[ok]
            ins.append(v[np.abs(x) < hd])
            wings.append(v[(np.abs(x) > hd) & (np.abs(x) < x_wing)])
            base.append(v[np.abs(x) >= x_wing])
        ins, wings, base = (np.concatenate(a) if a else np.array([]) for a in (ins, wings, base))
        if len(ins) < 10 or len(base) < 10:
            return np.nan, np.nan
        dw = np.mean(wings) - np.mean(base) if len(wings) >= 10 else np.nan
        return np.mean(ins) - np.mean(base), dw

    d_in, d_w = level(centres)
    shifts = np.arange(2 * x_max, 0.5 * P, 0.5 * x_max)
    ctrl = np.array([level(centres + s) for s in np.concatenate([shifts, -shifts])] or [[np.nan, np.nan]])
    out = []
    for j, d in enumerate((d_in, d_w)):
        c = ctrl[:, j]
        c = c[np.isfinite(c)]
        out.append(float((d - c.mean()) / c.std()) if len(c) >= 5 and c.std() > 0 and np.isfinite(d) else np.nan)
    return out


VARIANTS = {"w3": dict(prep_kw=dict(window=3.0)), "w6": dict(prep_kw=dict(window=6.0)),
            "seed2": dict(seed=2), "seed3": dict(seed=3),
            # added for the Kepler run, after Kipping et al. (2022), who required a moon signal to survive several
            # detrending algorithms on both SAP and PDC flux: a robust cosine filter (their CoFiAM uses cosines)
            # and the same biweight on the simple-aperture flux instead of the PDC-corrected flux
            "cosine": dict(prep_kw=dict(method="cosine")), "sap": dict(),
            # refit with wider planet priors, run only when the search's fit piled up at a planet prior edge
            "wide": dict(wide_priors=True)}
if MISSION == "jwst":
    # JWST: the detrending variants are other models of the visits' systematics (jwst.prepare_lightcurve): a quadratic
    # in time, a line plus an exponential ramp from each exposure's start, Pandora's biweight (3 T14) within each
    # segment, and the default line fitted with the transit masked over 2 T14 instead of 1.2 T14. Window lengths
    # (w3, w6), the cosine filter and the SAP flux do not apply to a visit of a few transit durations.
    for _k in ("w3", "w6", "cosine", "sap"):
        VARIANTS.pop(_k)
    VARIANTS.update({"poly2": dict(prep_kw=dict(sysmodel="quadratic")), "ramp": dict(prep_kw=dict(sysmodel="ramp")),
                     "biweight": dict(prep_kw=dict(sysmodel="biweight", window=3.0)),
                     "mask2": dict(prep_kw=dict(mask=2.0))})
PLANET_EDGE = "widen it"            # Pandora's warning text for a planet prior edge (a/R*, r_p, P, t0 offset)
# Rejections that only say the signal cannot be tested (fewer than two transits left once the strongest is
# removed): they keep the signal out of the survivors but put it in a separate "cannot be tested" tier
UNTESTABLE = "untestable: "
# minimum ln B of the aligned test refitted without its strongest transit (rule "moon transit rests on one
# transit"). Set from the end-to-end injections of the final Kepler run, before looking at the real signals: of
# the 31 injected moons that pass every other test and have this refit, 2.8 keeps 28 (90 %); 3.0 kept 25 (81 %)
ALIGNED_DROP1_MIN = 2.8
MOON_LIMIT = "size / mass limit"    # ... and for a moon at its largest radius or mass
# Pandora reruns, most often decisive first (first run: 53 of 73 signals vanished without their two strongest
# transits, 43 without the strongest, 30 failed each detrending variant, 19-24 each seed), so that rank.vet_all
# can cancel a signal's remaining reruns once one of them has rejected it. "aligned": massless moon on the light
# curve with every transit moved onto the linear ephemeris (see _massless_moon; added after the full-archive run,
# where 14 signals had passed every other check). "light" (massless moon, transits not aligned) is a diagnostic
# only: a moon dip next to ingress or egress can stand in for part of a timing shift, so it rejects too little.
# "wing" (added for the Kepler run): the aligned test on the points outside the planet's transit only, i.e.
# evidence from the moon's own transits away from the planet's. In the full TESS archive every signal that passed
# all other checks dropped below ln B 3 there (TOI-1130 c: 406 -> 21, resting on one transit). It is a diagnostic
# until injected moons show how many real moons keep their evidence outside the transit (part_rejects: False).
# "gp" (Kepler run, after a review of Pandora's source): the test with a simultaneous GP noise model on the light
# curve that was not detrended first (see _gp_detect); rejects only an explicit non-detection.
# "depth" (added 2026-11-30, after both final runs): the test with a free transit depth per sector or quarter in both
# models (depthfit.py; prior calibrated on ordinary planets, scripts/depth_scatter.py). Placed last among the
# rejecting reruns so that it only acts on what every other test lets through. Before it was adopted it was run on
# every end-to-end injected moon with a Pandora signal (scripts/depth_rerun.py): TESS 0 of 10 passing moons lost,
# Kepler see results_kepler2/SUMMARY.md.
V1_PANDORA_PARTS = ["wide", "drop2", "drop1", "aligned", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp",
                    "depth", "wing"]
if MISSION == "jwst":  # the systematics variants in place of the detrending ones (scripts/jwst_rank.py's order)
    V1_PANDORA_PARTS = ["wide", "aligned", "drop2", "drop1", "poly2", "ramp", "biweight", "mask2", "seed3", "seed2",
                        "gp", "depth", "wing"]
# v2 rule set (config.GAUNTLET, gauntlet2.py): the search fit's consistency test first (it also decides whether the
# signal is a Pandora signal at all), the aligned test with shrunk timing offsets and the density cap in place of the
# refits without the strongest transits and the aligned test, then the shared reruns
V2_PARTS = ("consist", "aligned_s", "cap")
V2_PANDORA_PARTS = ["consist", "wide", "aligned_s", "cap", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp",
                    "depth", "wing"] if MISSION != "jwst" else V1_PANDORA_PARTS
PANDORA_PARTS = V2_PANDORA_PARTS if GAUNTLET == "v2" else V1_PANDORA_PARTS
LIGHT_MASS_FRACTION = 1e-3  # massless moon: M_moon <= this x the planet's lowest prior mass
WING_EDGE = 0.6  # outside-the-transit test keeps points more than this many T14 from the aligned mid-transit
# flags that do not by themselves rule a signal out before the Pandora reruns
CONTEXT_FLAGS = ("diluted (CROWDSAP < 0.9)", "mostly full-frame-image data")


def pandora_parts(parts=None, *, gauntlet=None):
    """The requested Pandora reruns that are enabled by the current rules, in screening order."""
    if parts is None:
        parts = PANDORA_PARTS
        if gauntlet is not None and gauntlet != GAUNTLET:
            parts = V2_PANDORA_PARTS if gauntlet == "v2" else V1_PANDORA_PARTS
    parts = list(parts)
    if any(part in V2_PARTS for part in parts):
        from . import gauntlet2
        return [part for part in parts if gauntlet2.part_enabled(part)]
    return parts


def _context(pid):
    """What every check of one planet needs: its search outputs and the star's light curve."""
    if "planets" not in search._G:
        search._init()
    summ = json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())
    if summ["row"].get("status") != "ok":
        raise ValueError(f"No successful search for {pid}")
    st = search.star_setup(int(summ["row"]["tic"]))
    g, why = st["fits"][pid]
    if why != "ok" or any(not np.isclose(g[k], summ["row"]["g_"+k], rtol=1e-8, atol=1e-9)
                          for k in ("k","aR","P","T0","T14")):
        raise ValueError(f"Changed planet fit for {pid}. Rebuild search products before screening.")
    keep, _ = search.planet_keep(pid, st)
    return dict(row=summ["row"], extra=summ["extra"], st=st, p=st["pl"][st["pl"].pid == pid].iloc[0], g=g,
                why=why, keep=keep, lcd=st["lcd"],
                trans=_transits(pid))


def _transits(pid):
    """Per-transit fits of a planet; an empty table when the search saved none (no transit fitted well)."""
    path = search.OUT / search.safe_name(pid) / "transits.csv"
    if path.exists():
        return pd.read_csv(path)
    cols = ["epoch", "Tc_pred", "npts", "cadence_s", "cov_in", "cov_ing", "cov_egr", "cov_pre", "cov_post", "Tc",
            "Tc_err", "Tc_err_curv", "s", "s_err", "delta", "delta_err", "chi2_red", "at_edge", "good"]
    return pd.DataFrame({k: pd.Series(dtype=bool if k in ("good", "at_edge") else float) for k in cols})


def vet_one(pid, pandora_checks=True):
    """All checks for one planet in one process; pandora_checks=False skips the (slow) Pandora reruns."""
    c = _context(pid)
    res = vet_base(pid, c)
    if pandora_checks:
        for part in pandora_parts():
            res.update(vet_pandora_part(pid, part, c))
    return res


def vet_base(pid, c=None):
    """The quick checks: centroids, background, momentum dumps, the widened-zone stacking retest, single-transit
    depths, the largest moon TTV, and star/system context."""
    import pandoramoon as pandora
    c = c or _context(pid)
    row, extra, st, p, g, keep, lcd, trans = (c[k] for k in ["row", "extra", "st", "p", "g", "keep", "lcd", "trans"])
    t, sector, cad = lcd.time[keep], lcd.sector[keep], lcd.cadence_s[keep]
    res = dict(pid=pid, tic=int(row["tic"]), refit_status=c["why"])
    P, T14 = g["P"], g["T14"]
    half = row["fit_halfwidth_d"]
    centres = trans["Tc"].where(trans["good"], trans["Tc_pred"]).to_numpy()
    x_wing = 0.5 * T14 + max(row.get("tau_max_d") or 0.0, 0.1 * T14)
    x_max = max(half, x_wing + T14)

    # centroid and background
    mask = np.zeros(len(t), bool)
    for cc in centres:
        mask |= np.abs(t - cc) < x_wing
    fd = _detrend_aux(t, lcd.flux[keep], sector, mask, max(4 * T14, 0.5))  # flux deviation (planet masked)
    for name, y in [("centr_col", lcd.centr1[keep]), ("centr_row", lcd.centr2[keep]), ("bkg", lcd.bkg[keep])]:
        yd = _detrend_aux(t, y, sector, mask, max(4 * T14, 0.5))
        res[f"z_{name}_in"], res[f"z_{name}_wing"] = aux_test(t, yd, centres, T14, x_wing, x_max, P)
        if name != "bkg":
            res[f"z_{name}_follow"] = aux_follow(t, yd, fd, centres, T14, x_wing, x_max, P)

    # momentum dumps in the transit windows
    dumps = lcd.dump_times
    n_with = sum(np.any(np.abs(dumps - cc) < half) for cc in centres)
    res["frac_windows_with_dump"] = n_with / max(len(centres), 1)
    jk = extra.get("jackknife", {})
    if jk.get("top_epoch") is not None:
        _, _, T0ref = search.planet_priors(p, g, t)
        tc_top = T0ref + jk["top_epoch"] * P
        res["dump_near_top_epoch"] = bool(np.any(np.abs(dumps - tc_top) < 0.5 * T14 + 0.1))
        res["top_epoch_sector"] = int(sector[np.argmin(np.abs(t - tc_top))])

    # Stacking signal re-tested on the measured transit times, with the hidden planet zone widened by the
    # planet's timing scatter (at least 30 min each side): a dip that only lives at the transit edges is
    # the planet's own ingress/egress smeared by timing offsets, not a moon
    if np.isfinite(_num(row.get("ose_z"))) and np.isfinite(_num(row.get("tau_max_d"))):
        from . import ose
        priors0, _, T0ref0 = search.planet_priors(p, g, t)
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            lcp0 = pandora.prepare_lightcurve(t, lcd.flux[keep], t0=T0ref0, period=P, duration=T14, priors=priors0,
                                              **search.prep_kw_for(p, g, priors0))
        ta, fa = lcp0["time_all"], lcp0["flat"]
        cad_d = cad / 86400
        in_tr = np.abs(tr.phase(ta, g["T0"], P)) < 0.5 * T14 + 2 * cad_d
        sig = search.sector_sigma(sector, fa, in_tr)
        w = np.where(np.isfinite(sig) & (sig > 0), 1 / sig**2, 0)
        widen = max(30 / 1440, 2 * _num(row.get("oc_rms_min"), 0.0) / 1440)
        o = ose.run(ta, fa, w, trans["Tc"].dropna().to_numpy(), P, T14 + 2 * widen,
                    _num(row.get("tau_min_d")), _num(row.get("tau_max_d")), cad_d)
        if o is not None and "ose_z" in o:
            res["ose_z_wide"], res["ose_widen_min"] = o["ose_z"], 1440 * widen

    # Single-transit depth anomalies (an extra body, flare or systematic inside one transit)
    gtr = trans[trans.good]
    if len(gtr) >= 3:
        w = 1 / gtr.delta_err**2
        dbar = np.sum(w * gtr.delta) / np.sum(w)
        res["max_depth_dev_sigma"] = float(np.max(np.abs(gtr.delta - dbar) / gtr.delta_err))
        res.update(depth_extremes(gtr.delta.to_numpy(float), gtr.delta_err.to_numpy(float)))

    res.update(depth_check(c))
    res.update(stack_timing(c))

    # Prograde circular envelope at q=1. Use the amplitude for arbitrary sampled phases.
    if row.get("t_hill_d"):
        res["ttv_rms_max_moon_min"] = float(0.4895 * np.cbrt(2.) / 2 * row["t_hill_d"] * 1440)

    # star / system context
    trend = lcd.flux / st["flat0"]
    res["var_amp_ppm"] = float(1e6 * 0.5 * np.subtract(*np.nanpercentile(trend, [95, 5])))
    res["n_planets_star"] = int(row["n_planets_star"])
    res["crowdsap_min"] = row.get("crowdsap_min")
    res["frac_qlp"] = row.get("frac_qlp")
    res["det_warnings"] = " | ".join(extra.get("det_warnings", []))
    return res


# Screening envelope for a nominal radius ratio 0.7, not a physical upper bound.
MOON_DEPTH_GAIN = 1.49


def depth_contrasts(depth, err, groups=None):
    """One epoch (or prespecified group) versus its disjoint complement.

    Under the envelope null every mean lies in [B, 1.49 B]. For independent
    Gaussian depth estimates with known errors the one-sided differences have
    nonpositive means. Bonferroni covers both directions and all tested groups
    without assuming independence between contrasts. Never sort on depth.
    """
    from scipy.special import log_ndtr, ndtri_exp
    d, e = np.asarray(depth, float), np.asarray(err, float)
    if len(d) < 2 or not (np.isfinite(d).all() and np.isfinite(e).all() and (e > 0).all()):
        return np.nan, np.nan
    w = e ** -2
    sw, sy = w.sum(), w @ d
    weights, sums = [w], [w * d]
    if groups is not None:
        _, idx, counts = np.unique(groups, return_inverse=True, return_counts=True)
        use = (counts > 1) & (counts < len(d) - 1)
        weights.append(np.bincount(idx, weights=w)[use])
        sums.append(np.bincount(idx, weights=w*d)[use])
    a, y = np.concatenate(weights), np.concatenate(sums)
    b = sw - a
    if np.any(b <= 0):
        return np.nan, np.nan
    left, right = y/a, (sy-y)/b
    gain = MOON_DEPTH_GAIN

    def adjusted(z):
        logp = min(np.log(0.5), log_ndtr(-np.max(z)) + np.log(2 * len(z)))
        return float(-ndtri_exp(logp))

    return (adjusted((left - gain * right) / np.sqrt(1/a + gain**2/b)),
            adjusted((right - gain * left) / np.sqrt(1/b + gain**2/a)))


def depth_extremes(d, e):
    excess, deficit = depth_contrasts(d, e)
    return dict(depth_excess_sigma=excess, depth_deficit_sigma=deficit)


def epoch_depths(c):
    """Depth of every well-covered transit at the linear ephemeris, with the template shape fixed (no shift or
    stretch) and a local line, on the first-pass detrended flux; errors scaled by the red-noise factor beta.
    Unlike the per-transit fits, this keeps epochs without a 5-sigma depth (those are never marked good)."""
    row, g, st, keep, lcd, trans = (c[k] for k in ["row", "g", "st", "keep", "lcd", "trans"])
    t, cad, sector = lcd.time[keep], lcd.cadence_s[keep], lcd.sector[keep]
    y = st["flat0"][keep] - 1
    e = st["sig0"][keep] * max(_num(row.get("beta"), 1.0), 1.0)
    T0, P = _num(row.get("T0_lin")), _num(row.get("P_lin"))
    if not (np.isfinite(T0) and np.isfinite(P)):
        T0, P = g["T0"], g["P"]
    half = min(0.5 * g["T14"] + max(g["T14"], tr.MIN_BASELINE_D), _num(row.get("fit_halfwidth_d"), np.inf))
    covered = ((trans.cov_in > 0.7) & (trans.cov_ing > 0.5) & (trans.cov_egr > 0.5) & (trans.cov_pre > 0.4)
               & (trans.cov_post > 0.4))
    tmpl = tr.Template(g, np.unique(cad))
    out = []
    for n in trans.loc[covered, "epoch"].astype(int):
        tc = T0 + n * P
        m = (np.abs(t - tc) < half) & np.isfinite(y) & np.isfinite(e) & (e > 0)
        if m.sum() < tr.MIN_PTS_TRANSIT:  # same minimum as the per-transit fits
            continue
        dt = t[m] - tc
        X = np.stack([np.ones_like(dt), dt, -tmpl(dt, cad[m])], axis=1)
        w = 1 / e[m] ** 2
        A = X.T @ (X * w[:, None])
        try:
            sol = np.linalg.solve(A, X.T @ (w * y[m]))
            var = np.linalg.inv(A)[2, 2]
        except np.linalg.LinAlgError:
            continue
        chi2 = float(np.sum(w * (y[m] - X @ sol) ** 2))
        out.append((n, int(np.median(sector[m])), float(sol[2]),
                    float(np.sqrt(var * max(1.0, chi2 / max(m.sum() - 3, 1))))))
    return pd.DataFrame(out, columns=["epoch", "sector", "depth", "depth_err"])


def _wmean(x, err):
    w = 1 / np.asarray(err, float) ** 2
    return float(np.sum(w * np.asarray(x, float)) / np.sum(w)), float(1 / np.sqrt(np.sum(w)))


def depth_check(c):
    """Test all covered epochs, including weak fits, without selecting deep references."""
    d = epoch_depths(c)
    res = dict(n_depth_epochs=len(d), depth_missing_sigma=np.nan, depth_min_ratio=np.nan, depth_step_sigma=np.nan,
               depth_season_sigma=np.nan, depth_trend_sigma=np.nan, depth_method="disjoint-v1")
    if len(d) < 2:
        return res
    excess, deficit = depth_contrasts(d.depth, d.depth_err, d.sector)
    res["depth_missing_sigma"] = max(excess, deficit)
    mean, _ = _wmean(d.depth.to_numpy(), d.depth_err.to_numpy())
    if mean > 0:
        res["depth_min_ratio"] = float(d.depth.min() / mean)
    res["depth_step_sigma"] = _group_step_sigma(d, "sector")
    res["depth_trend_sigma"] = _trend_sigma(d)
    if MISSION == "kepler":
        # Kepler rolls every quarter, so each star falls on one of four CCD positions by season (Q1, Q5, ... share
        # one; Q0 was taken in Q1's orientation). Apertures and contamination repeat by season, and with ~one
        # transit per quarter the sector test above cannot see it (KOI-1103.01, KOI-1255.01: transits one year
        # apart deeper than the others, 42 % and 74 % of the aperture's light from other stars)
        d = d.assign(season=np.maximum(d.sector, 1) % 4)
        res["depth_season_sigma"] = _group_step_sigma(d, "season")
    return res


def _trend_sigma(d):
    """A steady change of the transit depth with time (impact parameter drifting under a companion's pull, or a
    slow contamination change; KOI-1772.01: 31,000 -> 51,000 ppm over four years), in sigma. Moon-aware like the
    step tests: a moon deepens transits at random, so the slope is tested against the scatter about the line
    (errors scaled by it, never below 1), F-test with 1 and n - 2 degrees of freedom."""
    from scipy.stats import f as fdist, norm
    if len(d) < 4:
        return np.nan
    x = d.epoch.to_numpy(float)
    y, w = d.depth.to_numpy(float), 1 / d.depth_err.to_numpy(float) ** 2
    X = np.stack([np.ones_like(x), x - np.average(x, weights=w)], axis=1)
    A = X.T @ (X * w[:, None])
    sol = np.linalg.solve(A, X.T @ (w * y))
    chi2_line = float(np.sum(w * (y - X @ sol) ** 2))
    chi2_flat = float(np.sum(w * (y - np.average(y, weights=w)) ** 2))
    dof = len(d) - 2
    s2 = max(chi2_line / dof, 1.0)
    return float(norm.isf(max(fdist.sf((chi2_flat - chi2_line) / s2, 1, dof), 1e-300)))


def _group_step_sigma(d, key):
    """Depth differences between groups of transits (sectors, Kepler seasons) beyond the scatter within groups, in
    sigma. Moon-aware: a moon deepens transits at random, which raises the scatter within groups as much as
    between them; a contamination change raises only the between-group part. F-test of the two, with the formal
    errors scaled by the within-group scatter (never below 1). End-to-end injections: the formal-error chi^2
    flagged 10 of 102 injected moons as depth steps."""
    from scipy.stats import f as fdist, norm
    grp = d.groupby(key)
    if grp.ngroups < 2 or len(d) - grp.ngroups < 2:
        return np.nan
    ms = grp.apply(lambda x: _wmean(x.depth, x.depth_err)[0])
    ws = grp.apply(lambda x: float(np.sum(1 / x.depth_err**2)))
    dbar = float(np.sum(ms * ws) / np.sum(ws))
    chi2_b, dof_b = float(np.sum(ws * (ms - dbar) ** 2)), grp.ngroups - 1
    chi2_w = float(np.sum((d.depth - d[key].map(ms)) ** 2 / d.depth_err**2))
    dof_w = len(d) - grp.ngroups
    s2 = max(chi2_w / dof_w, 1.0)
    return float(norm.isf(max(fdist.sf((chi2_b / dof_b) / s2, dof_b, dof_w), 1e-300)))


def _runs(key, det):
    """The ln B of every run behind a median-of-seeds decision (search.detect_screen, SEED_MEDIAN), as
    {"runs_<key>": "a b c ..."}; {} when the rerun was decided by a single run."""
    r = det.get("dlnz_runs") if isinstance(det, dict) else None
    result = {f"runs_{key}": " ".join(f"{x:.17g}" for x in r), f"spread_{key}": float(np.ptp(r))} if r else {}
    if isinstance(det, dict) and "jk_passed" in det:
        result[f"jk_passed_{key}"] = bool(det["jk_passed"])
    elif isinstance(det, dict) and "jackknife" in det:
        result[f"jk_passed_{key}"] = bool(det["jackknife"]["passed"])
    return result


def vet_pandora_part(pid, part, c=None):
    """See _vet_pandora_part; every rerun of a signal whose search fit hit a planet prior edge uses the wider
    priors (search.WIDE_PRIORS), so that the reruns do not inherit the default priors' unreliable Bayes factor."""
    c = c or _context(pid)
    wide = PLANET_EDGE in " | ".join((c.get("extra") or {}).get("det_warnings", []) or [])
    old, search.FORCE_WIDE = search.FORCE_WIDE, wide
    try:
        r = _vet_pandora_part(pid, part, c)
    finally:
        search.FORCE_WIDE = old
    if wide and r:
        r["wide_priors"] = True
    return r


def _vet_pandora_part(pid, part, c=None):
    """One Pandora rerun: another detrending window or sampler seed (w3, w6, seed2, seed3), or the planet+moon
    vs planet-only test refitted without the one or two transits that carry most of Pandora's signal
    (drop1, drop2; Pandora's own jackknife only removes the top transit's chi2 share, without refitting)."""
    import pandoramoon as pandora
    c = c or _context(pid)
    p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
    if part in V2_PARTS:
        from . import gauntlet2
        return gauntlet2.run_part(part, c)
    if part in ("light", "aligned"):
        return _massless_moon(c, aligned=part == "aligned")
    if part == "wing":
        return _outside_transit(c)
    if part == "gp":
        return _gp_detect_jwst(c) if MISSION == "jwst" else _gp_detect(c)
    if part == "depth":
        return _depth_detect(c)
    if part in VARIANTS:
        if part == "wide" and PLANET_EDGE not in " | ".join((c.get("extra") or {}).get("det_warnings", []) or []):
            return {}  # only needed when the search's fit hit a planet prior edge
        if part == "sap":
            if lcd.sap is None or not np.isfinite(lcd.sap[keep]).all():
                return {"na_sap": True}
            lcd = lcd.select(np.ones(len(lcd), bool))
            lcd.flux = lcd.sap
        try:
            with warnings.catch_warnings():
                warnings.simplefilter("ignore")
                r, _, _, _ = search.analyse_planet(p, g, lcd, keep, [], pandora_only=True, **VARIANTS[part])
            out = {f"dlnz_{part}": r["dlnz"], f"cand_{part}": bool(r["candidate"]), **_runs(part, r)}
            if part == "wide":
                out["warn_wide"] = " | ".join(r.get("warnings") or [])
            return out
        except (IndexError, RuntimeError, ValueError) as e:
            return {f"dlnz_{part}": np.nan, f"cand_{part}": False, f"error_{part}": f"{type(e).__name__}: {e}"}
        except (ZeroDivisionError, FloatingPointError, np.linalg.LinAlgError) as e:
            # a numerical failure of the detrending itself (wotan's cosine filter on a very short segment): the
            # rerun did not run, which is no evidence against the signal (an end-to-end injection hit this)
            return {f"dlnz_{part}": np.nan, f"note_{part}": f"not run: {type(e).__name__}: {e}"}
    n_drop = int(part[-1])
    jk = c["extra"].get("jackknife", {})
    ep_d = dict(zip(jk.get("epochs", []), jk.get("dchi2_epochs", [])))
    top = sorted(ep_d, key=ep_d.get, reverse=True)
    if len(top) - n_drop < 2:  # fewer than two transits would be left: not a test of anything
        return {f"dlnz_{part}": np.nan, f"untestable_{part}": True}
    t, sector, cad = lcd.time[keep], lcd.sector[keep], lcd.cadence_s[keep]
    priors, _, T0ref = search.planet_priors(p, g, t)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lcp = pandora.prepare_lightcurve(t, lcd.flux[keep], t0=T0ref, period=g["P"], duration=g["T14"],
                                         priors=priors, **search.prep_kw_for(p, g, priors))
    ep_pts = np.round((lcp["time"] - T0ref) / g["P"]).astype(int)
    sel = ~np.isin(ep_pts, top[:n_drop])
    inside = np.abs(tr.phase(lcp["time"], g["T0"], g["P"])) < 0.5 * g["T14"]
    if np.unique(ep_pts[sel & inside]).size < 2:
        return {f"dlnz_{part}": np.nan, f"untestable_{part}": True}
    like = search.planet_likelihood(lcp, cad, sector, g["P"], sel=sel)
    try:
        det = search.detect_screen(like, priors, need="dlnz")
        return {f"dlnz_{part}": det["dlnz"], **_runs(part, det)}
    except (IndexError, RuntimeError, ValueError) as exc:
        return {f"dlnz_{part}": np.nan, f"error_{part}": str(exc)}


def align_transits(tw, trans, row, T14, edge=1.1):
    """Times mapped so that every well-measured transit sits on the linear ephemeris with the template duration:
    each epoch is shifted by its O-C, and its in-transit part (|t - Tc| <= edge x T14 / 2) is also scaled by 1 / s
    (s: the fitted duration stretch); the rest of the window is only shifted, so a moon dip outside the planet's
    transit keeps its distance from the planet. Fluxes are not touched."""
    T0, P = _num(row.get("T0_lin")), _num(row.get("P_lin"))
    if not (np.isfinite(T0) and np.isfinite(P)):
        return tw
    out = np.array(tw, dtype=float)
    ep = np.round((out - T0) / P).astype(int)
    h = 0.5 * edge * T14
    for r in trans[trans["good"].astype(bool)].itertuples():
        sel = ep == r.epoch
        if not sel.any() or not np.isfinite(r.Tc):
            continue
        s = r.s if np.isfinite(r.s) and r.s > 0 else 1.0
        u = out[sel] - r.Tc
        u = np.where(np.abs(u) <= h, u / s, np.sign(u) * (h / s + np.abs(u) - h))
        out[sel] = T0 + r.epoch * P + u
    return out


def _massless_moon(c, aligned):
    """Planet+moon vs planet-only with a massless moon (M_moon <= LIGHT_MASS_FRACTION x the planet's lowest prior
    mass), which shows only through its own transits, not through the planet's barycentric wobble; aligned=True
    also moves every transit onto the linear ephemeris first (align_transits).

    Pandora's prior lets a moon weigh up to half the planet whatever its radius, so changes in the planet's own
    transit times or durations (from other planets, spots, systematics, a grazing eclipse) can earn a large Bayes
    factor with a small, impossibly dense moon (full-archive run: 25 M_earth inside 1 R_earth for HD 332231 b).
    A massless moon alone does not stop this, because a large moon dip next to ingress or egress fills part of a
    timing shift (HD 332231 b: ln B 987 -> 771). With the transits aligned, what is left is the moon's own
    transits; timing variations alone do not single out a moon, as unseen planets produce them too."""
    import pandoramoon as pandora
    p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
    t, sector, cad = lcd.time[keep], lcd.sector[keep], lcd.cadence_s[keep]
    priors, _, T0ref = search.planet_priors(p, g, t)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lcp = pandora.prepare_lightcurve(t, lcd.flux[keep], t0=T0ref, period=g["P"], duration=g["T14"],
                                         priors=priors, **search.prep_kw_for(p, g, priors))
    if aligned:
        lcp = dict(lcp, time=align_transits(lcp["time"], c["trans"], c["row"], g["T14"]))
    light = dict(priors, M_moon=pandora.Uniform(0.0, LIGHT_MASS_FRACTION * priors["M_planet"].lo))
    k = "aligned" if aligned else "light"
    try:
        det = search.detect_screen(search.planet_likelihood(lcp, cad, sector, g["P"]), light)
    except (IndexError, RuntimeError, ValueError) as e:
        return {f"dlnz_{k}": np.nan, f"cand_{k}": False, f"error_{k}": f"{type(e).__name__}: {e}"}
    res = {f"dlnz_{k}": det["dlnz"], f"cand_{k}": bool(det["candidate"]), **_runs(k, det)}
    if aligned and det["candidate"]:
        # refit without the transit that carries most of this fit's signal, as drop1 does for the full fit
        # (HD 207897 b, full-archive run: aligned ln B 4.5, without its strongest transit -1.2)
        ep_d = dict(zip(det["jackknife"].get("epochs", []), det["jackknife"].get("dchi2_epochs", [])))
        if len(ep_d) < 3:
            res["aligned_drop1_note"] = "too few transits"
            return res
        top = max(ep_d, key=ep_d.get)
        ep_pts = np.round((lcp["time"] - T0ref) / g["P"]).astype(int)
        sel = ep_pts != top
        centre = _num(c["row"].get("T0_lin"), g["T0"])
        period = _num(c["row"].get("P_lin"), g["P"])
        inside = np.abs(tr.phase(lcp["time"], centre, period)) < 0.5 * g["T14"]
        if np.unique(ep_pts[sel & inside]).size < 2:
            res["aligned_drop1_note"] = "fewer than two covered transits remain"
            return res
        like1 = search.planet_likelihood(lcp, cad, sector, g["P"], sel=sel)
        try:
            d1 = search.detect_screen(like1, light, need="dlnz", min_dlnz=ALIGNED_DROP1_MIN)
            res["dlnz_aligned_drop1"] = d1["dlnz"]
            res.update(_runs("aligned_drop1", d1))
        except (IndexError, RuntimeError, ValueError) as e:
            res["aligned_drop1_note"] = f"{type(e).__name__}: {e}"
    return res


def _outside_transit(c):
    """The aligned massless-moon test (see _massless_moon) on the points more than WING_EDGE x T14 from each
    aligned mid-transit: only dips beside the planet's transit, i.e. the moon's own transits, can give evidence.
    Changes of the planet's own transit depth or shape (contamination per sector, spots, detrending) cannot."""
    import pandoramoon as pandora
    p, g, lcd, keep, row = c["p"], c["g"], c["lcd"], c["keep"], c["row"]
    t, sector, cad = lcd.time[keep], lcd.sector[keep], lcd.cadence_s[keep]
    priors, _, T0ref = search.planet_priors(p, g, t)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lcp = pandora.prepare_lightcurve(t, lcd.flux[keep], t0=T0ref, period=g["P"], duration=g["T14"],
                                         priors=priors, **search.prep_kw_for(p, g, priors))
    lcp = dict(lcp, time=align_transits(lcp["time"], c["trans"], row, g["T14"]))
    light = dict(priors, M_moon=pandora.Uniform(0.0, LIGHT_MASS_FRACTION * priors["M_planet"].lo))
    T0 = _num(row.get("T0_lin")) if np.isfinite(_num(row.get("T0_lin"))) else g["T0"]
    P = _num(row.get("P_lin")) if np.isfinite(_num(row.get("P_lin"))) else g["P"]
    u = (lcp["time"] - T0 + 0.5 * P) % P - 0.5 * P
    # A long exposure centred outside the cut can still contain planetary ingress or egress.
    sel = np.abs(u) - 0.5 * cad[lcp["in_window"]] / 86400 > WING_EDGE * g["T14"]
    try:
        det = search.detect_screen(search.planet_likelihood(lcp, cad, sector, g["P"], sel=sel), light)
    except (IndexError, RuntimeError, ValueError) as e:
        return {"dlnz_wing": np.nan, "cand_wing": False, "error_wing": f"{type(e).__name__}: {e}"}
    return {"dlnz_wing": det["dlnz"], "cand_wing": bool(det["candidate"]), **_runs("wing", det)}


def stack_timing(c, min_transits=6):
    """Diagnostic (does not flag; see flags). Transit timing from the transits stacked per quarter (Kepler) or
    sector (TESS), for planets whose single
    transits are mostly too shallow to time (fewer than half of them 'good'): the aligned test cannot move those onto
    the linear ephemeris, and the smeared transit edges can pass for a moon's own transits.
    Kepler run: Kepler-318 c (KOI-1779.02) passed every rerun including the outside-the-transit test (ln B 534) with
    3 of 89 transits timed; its quarter stacks shift by up to 68 min (chi^2 34.6 for 14 quarters, p = 0.001) and
    stretch by up to 60 %."""
    from scipy.stats import chi2 as chi2_dist
    st, lcd, g, row, keep, trans = c["st"], c["lcd"], c["g"], c["row"], c["keep"], c["trans"]
    n_ep = int(_num(row.get("n_epochs"), 0))
    n_good = int(trans["good"].astype(bool).sum()) if len(trans) else 0
    if n_ep < min_transits or n_good >= 0.5 * n_ep:
        return {}
    t, f, e, cad, q = lcd.time, st["flat0"], st["sig0"], lcd.cadence_s, lcd.sector
    T0 = _num(row.get("T0_lin")) if np.isfinite(_num(row.get("T0_lin"))) else g["T0"]
    P = _num(row.get("P_lin")) if np.isfinite(_num(row.get("P_lin"))) else g["P"]
    half = 0.5 * g["T14"] + max(g["T14"], tr.MIN_BASELINE_D)
    ok = keep & np.isfinite(f) & np.isfinite(e) & (e > 0)
    ep = np.round((t - T0) / P).astype(int)
    u = t - (T0 + ep * P)
    tmpl = tr.Template(g, np.unique(cad[ok]))
    oc, err = [], []
    for s in np.unique(q[ok]):
        m = ok & (q == s) & (np.abs(u) < half)
        if m.sum() < 40:
            continue
        o = np.argsort(u[m])
        res = tr.fit_single(u[m][o], f[m][o], e[m][o], cad[m][o], tmpl, 0.0, half, min(0.6 * g["T14"], 0.3))
        if res is None or not (res["Tc_err"] > 0) or res["delta"] <= 3 * res["delta_err"]:
            continue
        oc.append(res["Tc"])
        err.append(res["Tc_err"])
    if len(oc) < 3:
        return {"n_stack_groups": len(oc)}
    oc, err = np.array(oc), np.array(err)
    w = err ** -2
    x2 = float(np.sum(w * (oc - np.sum(w * oc) / np.sum(w)) ** 2))
    return {"n_stack_groups": len(oc), "stack_ttv_chi2": x2, "stack_ttv_p": float(chi2_dist.sf(x2, len(oc) - 1)),
            "stack_ttv_rms_min": float(1440 * np.std(oc))}


def _depth_detect(c):
    """Pandora's test with a free transit depth per (sector, cadence) group in both models, integrated out with
    the prior width calibrated on ordinary planets (depthfit.py, scripts/depth_scatter.py): a depth that differs
    between sectors (neighbours' light, each product's and sector's contamination estimate) then no longer counts
    as a moon. Not run for a single group."""
    from . import depthfit
    p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
    taus = depthfit.group_taus(lcd, keep)
    if len(taus) < 2:
        return {"na_depth": True}
    try:
        with warnings.catch_warnings():
            warnings.simplefilter("ignore")
            r, lcp, det, _ = search.analyse_planet(p, g, lcd, keep, [], pandora_only=True, depth_tau=taus)
        out = {"dlnz_depth": r["dlnz"], "cand_depth": bool(r["candidate"]), **_runs("depth", r),
               "n_groups_depth": len(taus),
               "tau_depth_max": float(max(v[0] for v in taus.values()))}
        # the depth factors the planet-only model takes at its best fit (the steps between sectors it absorbs)
        like = search.planet_likelihood(lcp, lcd.cadence_s[keep], lcd.sector[keep], g["P"], depth_tau=taus)
        a, _ = depthfit.depth_factors(like, depthfit._model_flux0(like, det["best"]["planet"]))
        out["depth_factors"] = "; ".join(f"{k}:{x:.3f}" for k, x in zip(like.depth["labels"], a))
        return out
    except (IndexError, RuntimeError, ValueError) as e:
        return {"dlnz_depth": np.nan, "cand_depth": None, "error_depth": f"{type(e).__name__}: {e}"}


def _gp_detect(c, kernel="sho"):
    """Pandora's test with a simultaneous Gaussian-process noise model (pandoramoon.gp) on the light curve that was
    NOT detrended first: the GP (one SHO term; hyperparameters fitted outside the transit and moon windows) is fitted
    together with each model, so stellar variability cannot leave residuals across the masked transit.
    Review of Pandora (Nov 2026): on synthetic planet-only light curves of a star varying by ~0.1 % on 1.7-4.3 d,
    the default detrending (biweight, window 4 T14, mask 1 T14) gave false moon candidates in 3 of 3 cases (ln B
    +3.8 ... +18.7, beta 3.3), the GP mode none (-2.8 ... +2.1); white noise alone gave -0.8 ... -4.2.
    The fit windows use the star's own mass (Pandora's prepare_lightcurve assumes a solar mass for the moon reach)."""
    import pandoramoon as pandora
    from pandoramoon.gp import GP
    from .physics import M_SUN
    p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
    t, f, e = lcd.time[keep], lcd.flux[keep], lcd.err[keep]
    cad = lcd.cadence_s[keep]
    priors, _, _ = search.planet_priors(p, g, t)
    reach = pandora.moon_reach(per_bary=g["P"], priors=priors, M_star=float(p.ms) * M_SUN)
    near = np.abs(tr.phase(t, g["T0"], g["P"])) < reach + 1.5 * g["T14"]
    try:
        gp = GP.fit(t, f, e, mask=near, kernel=kernel)
        k = tr.exposure_factor(cad)
        if k > 1:
            off = (np.arange(k) + 0.5 - k / 2) / k
            ts = (t[:, None] + off[None, :] * (cad[:, None] / 86400)).ravel()
            like = pandora.Likelihood(ts, f, e, epoch_distance=g["P"], supersampling_factor=k, gp=gp)
        else:
            like = pandora.Likelihood(t, f, e, epoch_distance=g["P"], gp=gp)
        det = search.detect_screen(like, priors)
    except (IndexError, RuntimeError, ValueError, FloatingPointError) as ex:
        return {"dlnz_gp": np.nan, "error_gp": f"{type(ex).__name__}: {ex}"}
    amp, tau = getattr(gp, "amp", None), getattr(gp, "tau", None)  # None for multi-term kernels
    return {"dlnz_gp": det["dlnz"], "cand_gp": bool(det["candidate"]), **_runs("gp", det),
            "gp_amp_ppm": 1e6 * float(amp) if amp is not None else np.nan,
            "gp_tau_d": float(tau) if tau is not None else np.nan}


def _gp_detect_jwst(c):
    """JWST form of the simultaneous-GP rerun: Pandora's test on the light curve that was NOT detrended first, with
    the visits' systematics fitted together with each model: a line per exposure segment (offset and slope,
    marginalised), an SHO Gaussian process for the correlated noise, and a free offset at every flux step that
    GP.find_steps finds outside the planet's transits (mirror tilt events; never two within 2 T14, so that two breaks
    cannot carve out a moon's dip). Hyperparameters fitted with the planet's transits masked: a JWST visit has no
    stretch beyond the moon's reach (the masked zone of the TESS / Kepler rerun covers whole visits)."""
    import pandoramoon as pandora
    from pandoramoon.gp import GP
    from .jwst import SEG_GAP_D
    p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
    t, f, e = lcd.time[keep], lcd.flux[keep], lcd.err[keep]
    priors, _, _ = search.planet_priors(p, g, t)
    intr = np.abs(tr.phase(t, g["T0"], g["P"])) < 0.6 * g["T14"]
    for tc in g.get("tc_meas", []):
        intr |= np.abs(t - tc) < 0.6 * g["T14"]
    try:
        gp = GP.fit(t, f, e, mask=intr, kernel="sho", baseline="linear", gap=SEG_GAP_D,
                    steps=dict(min_sep=2 * g["T14"]))
        cad = lcd.cadence_s[keep]
        k = tr.exposure_factor(cad)
        off = (np.arange(k) + 0.5 - k / 2) / k
        ts = (t[:, None] + off[None, :] * (cad[:, None] / 86400)).ravel()
        like = pandora.Likelihood(ts, f, e, epoch_distance=g["P"], supersampling_factor=k, gp=gp)
        det = search.detect_screen(like, priors)
    except (IndexError, RuntimeError, ValueError, FloatingPointError, np.linalg.LinAlgError) as ex:
        return {"dlnz_gp": np.nan, "error_gp": f"{type(ex).__name__}: {ex}"}
    steps = getattr(gp, "steps", None)
    return {"dlnz_gp": det["dlnz"], "cand_gp": bool(det["candidate"]), **_runs("gp", det),
            "gp_amp_ppm": 1e6 * float(gp.amp) if gp.amp is not None else np.nan,
            "gp_tau_d": float(gp.tau) if gp.tau is not None else np.nan,
            "gp_n_steps": int(len(steps)) if steps is not None else 0}


def wide_rejects(cand_wide, warn_wide, error_wide=None):
    """The refit with wider planet priors rejects a signal when it failed, lost the signal, still has the moon at its
    size / mass limit, or still has the planet-only fit at a planet prior edge (which understates the planet-only
    evidence and so inflates ln B). A planet+moon fit at an edge does not: the prior holds it back, so its ln B is,
    if anything, understated (end-to-end injections: 6 real moons lost to edges of the moon fit)."""
    ww = warn_wide if isinstance(warn_wide, str) else ""
    planet_only_edge = any(x.startswith("planet only") and PLANET_EDGE in x for x in ww.split(" | "))
    return (isinstance(error_wide, str) or not _yes(cand_wide) or MOON_LIMIT in ww or planet_only_edge)


def _shared_decisions(record, gauntlet):
    """Preserve the measured V1 jackknife vote. V2 uses only evidence in shared refits."""
    if (gauntlet or GAUNTLET) != "v2":
        return record
    result = dict(record)
    for part in (*VARIANTS, "depth", "gp"):
        evidence = _num(record.get("dlnz_" + part))
        if np.isfinite(evidence):
            result["cand_" + part] = bool(evidence >= 3)
    return result


def part_rejects(part, res, *, gauntlet=None):
    """Whether this Pandora rerun alone already rejects the signal (same rules as flags)."""
    res = _shared_decisions(res, gauntlet)
    if part == "wing":  # diagnostic until validated on injected moons
        return False
    if part == "gp":   # only an explicit non-detection rejects (a failed GP fit does not)
        return res.get("cand_gp") is False
    if part == "depth":  # not run (a single depth group): no evidence either way
        return bool(res) and res.get("cand_depth") is False
    if part == "aligned":
        # only a lost signal stops the remaining reruns; its refit without the strongest transit is judged in
        # flags (ALIGNED_DROP1_MIN, set from the end-to-end injections), so every rerun runs for those signals
        return not _yes(res.get("cand_aligned"))
    if part == "wide":  # not needed (not run: {}), or a rejection by the same rule as in flags
        return bool(res) and wide_rejects(res.get("cand_wide"), res.get("warn_wide"), res.get("error_wide"))
    if part in VARIANTS:
        if not res or res.get(f"na_{part}") or isinstance(res.get(f"note_{part}"), str):
            return False  # not run (no SAP flux, a numerical failure of the detrending): no evidence either way
        return not _yes(res.get(f"cand_{part}"))
    if part == "light":  # diagnostic only
        return False
    if part in V2_PARTS:
        from . import gauntlet2
        return gauntlet2.part_rejects_v2(part, res)
    if res.get(f"untestable_{part}"):  # too few transits left to refit: untestable, not rejected
        return False
    d = _num(res.get(f"dlnz_{part}"))
    return bool(d < 3) if np.isfinite(d) else part == "drop1"


def _num(x, default=np.nan):
    """A finite float, or default (NaN from merged tables is not a value)."""
    try:
        x = float(x)
    except (TypeError, ValueError):
        return default
    return x if np.isfinite(x) else default


def _yes(x):
    """True only for a real True / nonzero number (NaN and None are not True)."""
    return bool(_num(x, 0.0))


def flags(v, row, *, gauntlet=None):
    """Reasons to doubt a candidate's signal, with rerun errors taken from the selected gauntlet."""
    v = _shared_decisions(v, gauntlet)
    f = []
    for k in ["centr_col", "centr_row"]:
        # a shift in the moon zone rejects only if the centroid also follows the flux there (aux_follow). End-to-end injections: one target's real centroid
        # wander in its moon zone (-4.2 sigma, no flux change) rejected 9 injected moons, which move no centroid.
        if abs(_num(v.get(f"z_{k}_wing"), 0.0)) > 3 and abs(_num(v.get(f"z_{k}_follow"), 0.0)) > 3:
            f.append(f"{k} shift in wing")
    if abs(_num(v.get("z_bkg_wing"), 0.0)) > 3:
        f.append("background feature in wing")
    if _yes(v.get("dump_near_top_epoch")):
        f.append("momentum dump at strongest transit")
    if _yes(row.get("sig_pandora")) and not str(v.get("pandora_checks") or "").startswith("skipped"):
        # reruns cancelled after another rerun had already rejected the signal are not counted
        gone = set(str(v.get("pandora_cancelled") or "").split(","))
        # only variants that ran count: older tables have no cosine / sap columns, and QLP has no SAP flux
        # (a rerun that crashed is caught by the "Pandora rerun ... failed" flag below)
        if any(not _yes(v.get(f"cand_{k}")) for k in VARIANTS
               if k not in gone and pd.notna(v.get(f"cand_{k}"))):
            f.append("Pandora result not robust to detrending/seed")
        d1, d2 = _num(v.get("dlnz_drop1")), _num(v.get("dlnz_drop2"))
        n_ep = _num(row.get("n_epochs"), np.inf)
        if "drop1" not in gone and (not np.isfinite(d1) or n_ep - 1 < 2):
            # with fewer than two transits left the refit tests nothing (two-transit planets)
            if not np.isfinite(d1) or d1 < 3:
                f.append(UNTESTABLE + "too few transits to test without the strongest one")
        elif "drop1" not in gone and d1 < 3:
            f.append("Pandora signal vanishes without the strongest transit")
        elif "drop2" not in gone and np.isfinite(d2) and d2 < 3:
            f.append("Pandora signal vanishes without the two strongest transits")
        # NaN: vetting tables from before this rerun existed
        if "aligned" not in gone and pd.notna(v.get("cand_aligned")):
            if not _yes(v.get("cand_aligned")):
                f.append("no moon transit once each transit's own timing and duration are taken out")
            elif isinstance(v.get("aligned_drop1_note"), str):
                f.append(UNTESTABLE + f"moon transit not testable without its strongest transit "
                         f"({v['aligned_drop1_note']})")
            elif _num(v.get("dlnz_aligned_drop1")) < ALIGNED_DROP1_MIN:  # NaN: not run (older tables)
                f.append((UNTESTABLE if n_ep - 1 < 2 else "") + "moon transit rests on one transit")
        if "gp" not in gone and v.get("cand_gp") is not None and pd.notna(v.get("cand_gp")) \
                and not _yes(v.get("cand_gp")):
            f.append("Pandora signal gone with a simultaneous GP noise model")
        if "depth" not in gone and v.get("cand_depth") is not None and pd.notna(v.get("cand_depth")) \
                and not _yes(v.get("cand_depth")):
            f.append("Pandora signal gone with a free transit depth per sector")
        for k in pandora_parts(gauntlet=gauntlet):
            # the wing test is a diagnostic; a failed GP fit is not evidence against the signal
            if k not in ("wing", "gp") and isinstance(v.get(f"error_{k}"), str):
                f.append(f"Pandora rerun {k} failed: {v[f'error_{k}']}")
        # warning texts come from the vetting (merged as det_warnings_vet; the search table has a count)
        w = v.get("det_warnings_vet", v.get("det_warnings"))
        ws = [x for x in (w.split(" | ") if isinstance(w, str) else []) if x.strip()]
        if any(PLANET_EDGE in x for x in ws):
            # a planet prior edge: decided by the refit with wider priors (with which all other reruns of this
            # signal ran too). Only the planet-only fit at an edge rejects: it understates the planet-only
            # evidence and so inflates ln B. The planet+moon fit at an edge is held back by the prior, so its ln B
            # is, if anything, understated (end-to-end injections: 6 real moons lost to edges of the moon fit).
            ww, cw = v.get("warn_wide"), v.get("cand_wide")
            ww = ww if isinstance(ww, str) else ""
            planet_only_edge = any(x.startswith("planet only") and PLANET_EDGE in x for x in ww.split(" | "))
            if cw is None or (isinstance(cw, float) and np.isnan(cw)) or isinstance(v.get("error_wide"), str):
                f.append("Pandora fit at a prior edge")  # the wide refit did not run
            elif not _yes(cw):
                f.append("Pandora signal gone with wider planet priors")
            elif MOON_LIMIT in ww:
                f.append("Pandora fit at a prior edge (moon at its size / mass limit, with wider planet priors)")
            elif planet_only_edge:
                f.append("planet-only fit at a prior edge, also with wider planet priors (ln B inflated)")
        elif any(MOON_LIMIT in x for x in ws):
            # a moon at its largest radius or mass repairs a misfit of the planet model: stays rejecting
            f.append("Pandora fit at a prior edge (moon at its size / mass limit)")
        elif any(("edge" in x or "prior" in x) for x in ws):
            f.append("Pandora fit at a prior edge")
    if np.isfinite(_num(v.get("depth_excess_sigma"))):
        # moon-aware form (see depth_extremes): a moon may deepen transits, but not beyond 1.49 x, and never
        # makes one shallower than the planet alone
        if _num(v.get("depth_excess_sigma")) > 5:
            f.append("one transit deeper than a moon can make it")
        if _num(v.get("depth_deficit_sigma"), 0.0) > 5:
            f.append("one transit shallower than the planet alone")
    elif _num(v.get("max_depth_dev_sigma"), 0.0) > 5:  # tables from before depth_extremes
        f.append("one transit has an anomalous depth")
    # stack_timing (stack_ttv_*) is recorded but does not flag: on 108 Kepler control planets without any signal its
    # chi^2 per degree of freedom has a median of 4.3 and a heavy tail (after rescaling the errors by the median,
    # 19 % of the controls still have p < 0.01), so it cannot tell timing variations from noise in shallow stacks
    if _num(v.get("depth_missing_sigma"), 0.0) > 5:
        f.append("transits missing or shallower than a moon allows at some covered epochs")
    if _num(v.get("depth_step_sigma"), 0.0) > 5:
        f.append("transit depth steps between sectors (aperture or contamination change)")
    if _yes(row.get("sig_ttv")) and _num(row.get("oc_rms_min"), 0.0) > _num(v.get("ttv_rms_max_moon_min"), np.inf):
        f.append("TTVs exceed circular prograde envelope")
    if _yes(row.get("sig_tdv")) and _num(row.get("tdv_rms_excess"), 0.0) > _num(row.get("tdv_rms_max_moon"), np.inf):
        f.append("TDVs exceed circular velocity envelope")
    if _yes(row.get("sig_ose")) and _num(row.get("ose_amp_ppm"), 0.0) > _num(row.get("ose_amp_max_ppm"), np.inf):
        f.append("stacked dip exceeds nominal depth envelope")
    if _yes(row.get("sig_ose")) and _num(v.get("ose_z_wide"), np.inf) < 3:
        f.append("stacking signal sits at the transit edges (gone with a wider hidden zone)")
    if _num(v.get("n_planets_star"), 1) > 1 and (_yes(row.get("sig_ttv")) or _yes(row.get("sig_tdv"))):
        f.append("known companion planet (planet-planet TTVs)")
    if _num(row.get("ttv_flag"), 0) == 1:
        f.append("known TTV planet (NASA Exoplanet Archive)")
    if _num(v.get("crowdsap_min"), 1.0) < 0.9:
        f.append("diluted (CROWDSAP < 0.9)")
    if "SPOC-2min" in str(row.get("dil_dropped") or ""):
        # dilution.correct dropped the SPOC group: its depth is below 1/3 of the full-frame-image depth, i.e.
        # the transit nearly vanishes in the small aperture centred on the target
        f.append("transit much shallower in the SPOC 2-min aperture (likely a neighbouring star)")
    if _num(v.get("frac_qlp"), 0.0) > 0.5:  # frac_qlp: share of points at cadences above 150 s
        f.append("mostly full-frame-image data")
    if (isinstance(row.get("moon_tests_skipped"), str) or row.get("ose_skipped") == "stable zone inside Roche limit"):
        # stable prograde zone (0.49 R_Hill) within ~1.5 Roche radii: no room for a long-lived moon large
        # enough for TESS (and its transit would merge with the planet's)
        f.append(UNTESTABLE + "outside nominal circular prograde search envelope")
    if isinstance(row.get("det_skipped"), str):
        f.append(UNTESTABLE + "Pandora detection failed: " + row["det_skipped"])
    if MISSION == "jwst" and _num(row.get("rp_re"), 0.0) > 109.2 * _num(row.get("rs"), np.inf):
        # WD 1856+534 b (JWST run): a planet of 10 Earth radii crossing a white dwarf of 1.4; the transit models
        # (batman's fit, capped at Rp/R* 0.6, and Pandora's) cannot describe it, and a moon repairs the misfit
        f.append("planet larger than its star (white-dwarf host): the transit model does not apply")
    if isinstance(v.get("vet_error"), str):
        f.append(f"vetting failed: {v['vet_error']}")
    return f


# Flags that describe the data or the system rather than the signal: kept with the signal as cautions, but they do
# not reject it (final screening of the Kepler study). The end-to-end injections showed that they reject real moons
# (Kepler, 29 screened injected moons: crowded aperture 17, thruster firing near the strongest transit 6, known TTV
# planet 5), while the physical reruns already cover what they guard against: refits without the strongest
# transits (a thruster firing or flaw in one transit), centroid and background shifts in the moon zone and depth
# steps between quarters (light from a neighbour), the aligned test (timing variations from other planets).
CAUTION_FLAGS = ("diluted (CROWDSAP < 0.9)", "momentum dump at strongest transit")
# "mostly full-frame-image data" (TESS QLP) stays rejecting: the Kepler injections say nothing about it
# Known planet-planet timing variations stay rejecting, also for Pandora signals: tried as cautions, they let 13 known
# TTV planets of the Kepler run through the aligned test (Kepler-30 c/d, Kepler-51 b/d, Kepler-289 c, ...), whose
# siblings are masked at linear ephemerides and whose transits are not all timed, so the aligned test cannot be
# trusted there. Moons around known TTV planets are therefore not recoverable by this search (measured end to end).
TTV_CONTEXT_FLAGS = ("known TTV planet (NASA Exoplanet Archive)", "known companion planet (planet-planet TTVs)")


# Flags about one detection channel only (timing, duration, stacking). They remove that channel; the signal is still
# rejected when no other channel is left. End-to-end injections: the stacked dip of a moon at 0.25 Hill radii sits at
# the planet's transit edges, so "gone with a wider hidden zone" rejected a 6 R_earth moon that Pandora found at ln B
# 3580 and that passed the aligned test. Pandora's own rerun flags stay general (noise that fools Pandora near the
# transit also corrupts the timing and stacking measurements).
CHANNEL_FLAGS = {"TTVs exceed circular prograde envelope": "ttv", "TDVs exceed circular velocity envelope": "tdv",
                 "stacked dip exceeds nominal depth envelope": "ose",
                 "stacking signal sits at the transit edges (gone with a wider hidden zone)": "ose"}


def screen_flags(r, *, gauntlet=None, differential=False):
    """(rejecting flags, cautions) of a screening record under the run's rule set (config.GAUNTLET)."""
    if (gauntlet or GAUNTLET) == "v2":
        from . import gauntlet2
        return gauntlet2.flags_v2(r, require_complete=not differential, differential=differential)
    reject, cautions = split_flags(flags(r, r, gauntlet="v1"), r)
    if not reject and _yes(r.get("sig_pandora")):
        from .completion import missing_parts
        missing = missing_parts(r, ["aligned", "drop1"] if differential else [*VARIANTS, "gp", "depth", "aligned", "drop1"])
        if "aligned" not in missing and not np.isfinite(_num(r.get("dlnz_aligned_drop1"))):
            missing.append("aligned")
        if _num(r.get("n_epochs")) >= 4 and not (_yes(r.get("untestable_drop2")) or
                                                np.isfinite(_num(r.get("dlnz_drop2")))):
            missing.append("drop2")
        if missing:
            reject.append(UNTESTABLE + "missing required reruns (" + ", ".join(sorted(missing)) + ")")
    return reject, cautions


def split_flags(f, row):
    """(rejecting flags, cautions) of a signal's flags: CAUTION_FLAGS are cautions; CHANNEL_FLAGS are cautions while
    another detection channel of the signal is untouched by them."""
    active = {ch for ch in ("pandora", "ttv", "tdv", "ose") if _yes(row.get(f"sig_{ch}"))}
    removed = {CHANNEL_FLAGS[x] for x in f if x in CHANNEL_FLAGS}
    keep_channels = bool(active - removed)
    rej, cau = [], []
    for x in f:
        if x in CAUTION_FLAGS:
            cau.append(x)
        elif x in CHANNEL_FLAGS and keep_channels:
            cau.append(f"{x} (that channel only)")
        else:
            rej.append(x)
    return rej, cau


def full_fit(pid, threads=14):
    """Pandora's full nested-sampling planet+moon vs planet-only comparison for one planet."""
    search._init()
    summary = json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())
    row = summary["row"]
    st = search.star_setup(int(row["tic"]))
    p = st["pl"][st["pl"].pid == pid].iloc[0]
    g, _ = st["fits"][pid]
    keep, _ = search.planet_keep(pid, st)
    extra = summary.get("extra") or {}
    wide = PLANET_EDGE in " | ".join(extra.get("det_warnings") or [])
    _, lcp, _, priors = search.analyse_planet(p, g, st["lcd"], keep, [], pandora_only=True, wide_priors=wide)
    like = search.planet_likelihood(lcp, st["lcd"].cadence_s[keep], st["lcd"].sector[keep], g["P"])
    from .pandora_adapter import full_sampler
    ns = full_sampler(like, priors, threads=threads, verbose=False)
    res = ns.run(accuracy="medium")
    # The analytic planet-only tail cancels in the ratio. Scale the raw
    # independent-run log ratio error by the sampled fraction of the evidence.
    if "dlogzerr" in res:
        res["dlogzerr"] *= np.exp(-res.get("logz_excluded_correction", 0.))
    keep_keys = ["logz", "logzerr", "dlogz", "dlogzerr"]
    return {k: float(res[k]) for k in keep_keys if k in res} | {"warnings": res.get("warnings", [])}
