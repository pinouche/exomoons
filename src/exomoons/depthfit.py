"""Transit depth per (sector, cadence) group as a nuisance parameter of both of Pandora's models.

Each product and each sector removes the light of neighbouring stars with its own aperture and its own
contamination estimate, so one planet's transit is deeper in some sectors than in others. Pandora can fit such
steps with a moon whose period divides the planet's (it then sits in the same place at every transit of a
sector). Rescaling each sector to one depth before the fit (dilution.py, sector mode) also removes the part of a
real moon's signal that changes a sector's mean depth, and makes noisy per-sector depths exact.

Here the depth factor a_g of every group g instead multiplies the transit deficit in the model,
flux = 1 - a_g (1 - model), in the planet-only model and in the planet+moon model alike, with the prior
a_g ~ Normal(1, tau_g^2). The deficit enters linearly, so a_g integrates out in closed form for every likelihood
call: with S2 = sum w D^2 and S1 = sum c D over the group's cadences (D = 1 - model, w = 1 / err^2,
c = 2 (1 - data) w, as in Pandora's kernel) and p = 1 / tau^2,

    -2 ln L_g = chi2_flat_g + [p (S2 - S1) - S1^2 / 4] / (S2 + p) + ln(1 + S2 / p)

(tau -> 0 gives Pandora's chi2_flat_g + S2 - S1 back). The prior is a core plus a wide tail (a mixture of two
such Normals, so the integral stays closed: TAUS below). A depth step between sectors then no longer counts as
evidence for a moon, the uncertainty of each sector's depth is carried into the evidence, and the extra freedom
costs its Occam factor in both models. A moon's own dip and its timing shifts are not depth factors and stay.

Use: search.planet_likelihood(..., depth_tau=group_taus(lcd, keep)) builds a pandoramoon Likelihood with the groups
attached (likelihood() below); the vet rerun "depth" runs Pandora's detection on it. Importing this module
lets pandoramoon.detect sample it (its _Model and model_flux are replaced by versions that fall back to the
originals for every Likelihood without groups).
"""
import numpy as np
from numba import njit

import pandoramoon as pandora
import pandoramoon.search as _psearch
import pandoramoon.sampling as _psampling
from pandoramoon.kernel import _window_model_runs
from pandoramoon.params import params_valid
from pandoramoon.sampling import LOGZERO, _theta

FIXED = -1.0  # precision of a group whose depth is held at the model's (tau = 0)


@njit(cache=True)
def _group_sums(n, los, his, flux_planet_w, flux_moon_w, factor, inv_var, lin_terms, grp, ng):
    """Per group: S2 = sum inv_var D^2 and S1 = sum lin_terms D over the output cadences in the transit windows,
    D = the cadence's mean deficit (the same cadences and block means as pandora's _window_chi2_runs)."""
    S2 = np.zeros(ng)
    S1 = np.zeros(ng)
    m = 0
    if factor <= 1:
        for k in range(len(los)):
            lo = los[k]
            for j in range(his[k] - lo):
                d = (1.0 - flux_planet_w[m + j]) + (1.0 - flux_moon_w[m + j])
                o = lo + j
                g = grp[o]
                S2[g] += inv_var[o] * d * d
                S1[g] += lin_terms[o] * d
            m += his[k] - lo
        return S2, S1
    out = -1
    end = 0
    s = 0.0
    for k in range(len(los)):
        p = los[k]
        hi = his[k]
        while p < hi:
            if out >= 0:
                if p < end:  # the run continues the open block
                    q = min(hi, end)
                    for j in range(m, m + q - p):
                        s += (1.0 - flux_planet_w[j]) + (1.0 - flux_moon_w[j])
                    m += q - p
                    p = q
                    continue
                d = s / (end - out * factor)
                g = grp[out]
                S2[g] += inv_var[out] * d * d
                S1[g] += lin_terms[out] * d
                out = -1
            o = p // factor
            start = o * factor
            if p == start:
                nb = (hi - p) // factor
                for b in range(nb):
                    s = 0.0
                    for j in range(m, m + factor):
                        s += (1.0 - flux_planet_w[j]) + (1.0 - flux_moon_w[j])
                    d = s / factor
                    g = grp[o + b]
                    S2[g] += inv_var[o + b] * d * d
                    S1[g] += lin_terms[o + b] * d
                    m += factor
                p += nb * factor
                if nb > 0:
                    continue
            out = o
            end = min(start + factor, n)
            s = 0.0
            q = min(hi, end)
            for j in range(m, m + q - p):
                s += (1.0 - flux_planet_w[j]) + (1.0 - flux_moon_w[j])
            m += q - p
            p = q
    if out >= 0:
        d = s / (end - out * factor)
        g = grp[out]
        S2[g] += inv_var[out] * d * d
        S1[g] += lin_terms[out] * d
    return S2, S1


@njit(cache=True)
def _term(S2, S1, p):
    """-2 ln L_g - chi2_flat_g for the prior Normal(1, 1 / p) (module docstring); p < 0: depth held fixed"""
    if p < 0:
        return S2 - S1
    return (p * (S2 - S1) - 0.25 * S1 * S1) / (S2 + p) + np.log1p(S2 / p)


@njit(cache=True)
def _marginal_chi2(S2, S1, prec, prec2, f2):
    """sum over groups of -2 ln L_g - chi2_flat_g with the prior (1 - f2) Normal(1, 1 / prec) + f2 Normal(1, 1 / prec2)
    (a core and a wide tail: the depth steps of ordinary planets have heavier tails than a Gaussian)"""
    tot = 0.0
    for g in range(len(S2)):
        c1 = _term(S2[g], S1[g], prec[g])
        if f2[g] > 0:
            c2 = _term(S2[g], S1[g], prec2[g])
            a1 = -0.5 * c1 + np.log1p(-f2[g])
            a2 = -0.5 * c2 + np.log(f2[g])
            mx = max(a1, a2)
            tot += -2.0 * (mx + np.log(np.exp(a1 - mx) + np.exp(a2 - mx)))
        else:
            tot += c1
    return tot


@njit(cache=True)
def _loglike_depth(u, D):
    """pandoramoon.sampling._loglike with the depth factors integrated out: D is a _Model's data tuple with
    (group of every output cadence, number of groups, precision 1 / tau^2 of every group's core, of its tail, the
    tail's weight) appended (24-28)"""
    th, lw = _theta(u, D)
    if not lw > LOGZERO:
        return LOGZERO
    if not params_valid(th[0], th[1], th[2], th[3], th[4], th[5], th[6], th[7], th[8], th[9], th[10], th[11],
                        th[12], th[13], th[14], th[15], th[16], th[17], th[18], th[19], D[0], D[1]):
        return -np.inf
    # the planet-only model's moon parameters are Pandora's planet-only values (moon inside the planet)
    los, his, fp, fm = _window_model_runs(th[0], th[1], th[2], th[3], th[4], th[5], th[6], th[7], th[8], th[9],
                                          th[10], th[11], th[12], th[13], th[14], th[15], th[16], th[17], th[18],
                                          th[19], D[0], D[2], D[3], D[4], None, D[8])
    S2, S1 = _group_sums(len(D[4]), los, his, fp, fm, D[1], D[5], D[6], D[24], D[25])
    return lw - 0.5 * (D[7] + _marginal_chi2(S2, S1, D[26], D[27], D[28]))


def _sums(like, flux):
    dep = like.depth
    d = 1.0 - np.asarray(flux, float)
    S2 = np.bincount(dep["grp"], weights=like.inv_var * d * d, minlength=dep["ng"])
    S1 = np.bincount(dep["grp"], weights=like.lin_terms * d, minlength=dep["ng"])
    return d, S2, S1


def depth_factors(like, flux):
    """Posterior mean depth factor of every group for a model flux at the likelihood's output cadence, and the
    flux with them applied"""
    dep = like.depth
    d, S2, S1 = _sums(like, flux)

    def mean(p):
        q = np.maximum(p, 0)
        return np.where(p < 0, 1.0, (0.5 * S1 + q) / (S2 + q + (p < 0)))
    a = mean(dep["prec"])
    f2 = dep["f2"]
    if np.any(f2 > 0):
        c1 = np.array([_term(x, y, p) for x, y, p in zip(S2, S1, dep["prec"])])
        c2 = np.array([_term(x, y, p) for x, y, p in zip(S2, S1, dep["prec2"])])
        l1, l2 = -0.5 * c1 + np.log1p(-f2), -0.5 * c2 + np.log(np.where(f2 > 0, f2, 1.0))
        w2 = np.where(f2 > 0, 1.0 / (1.0 + np.exp(np.clip(l1 - l2, -700, 700))), 0.0)
        a = (1 - w2) * a + w2 * mean(dep["prec2"])
    return a, 1.0 - a[dep["grp"]] * d


class _Model(_psampling._Model):
    """pandoramoon's _Model; with a depth-group Likelihood it samples _loglike_depth"""

    def __init__(self, like, priors, model, moon_phase, ld_correlation):
        super().__init__(like, priors, model, moon_phase, ld_correlation)
        dep = getattr(like, "depth", None)
        if dep is not None:
            if getattr(like, "gp", None) is not None:
                raise ValueError("depth groups and a simultaneous GP cannot be combined")
            self.D = self.D + (dep["grp"], int(dep["ng"]), dep["prec"], dep["prec2"], dep["f2"])
            self.ll = _loglike_depth


_model_flux0 = _psearch.model_flux


def _model_flux(like, params):
    """pandoramoon.search.model_flux (used by the epoch jackknife) with the depth factors at these parameters"""
    f = _model_flux0(like, params)
    if getattr(like, "depth", None) is None:
        return f
    return depth_factors(like, f)[1]


_psearch._Model = _Model
_psearch.model_flux = _model_flux


def group_label(sector, cadence):
    """the depth group of every point: 'S<sector>/<cadence s>' (Kepler: the quarter)"""
    return [f"S{int(s)}/{int(c)}" for s, c in zip(sector, cadence)]


# Prior of a group's depth factor: a core Normal(1, tau^2), tau^2 = TAU0^2 + (EPS (1 - c) / c)^2 for groups with a
# CROWDSAP c (SPOC 2-min and full-frame light curves, Kepler) and tau = TAU_QLP for QLP (no CROWDSAP), plus with weight
# F_TAIL a tail that adds TAU_TAIL in quadrature. Calibrated on ordinary planets, not on the moon signals:
# scripts/depth_scatter.py, the spread of one planet's transit depth between sectors or quarters on the light curve
# the moon tests see, all groups with a measured depth. TESS (all2): 303 random planets with SNR > 30, 2,581 groups;
# Kepler (kepler2): 302 planets, 4,199 quarters. The mixture beat a single Gaussian by 226 (TESS) and 374 (Kepler)
# in ln L. Its tail is loosely constrained, so the verdicts are checked with every prior the measured depths allow:
# the 95 % ends of the tail's width and weight (scripts/depth_prior_range.py -> <results>/depth_prior_range.json;
# EXOMOONS_DEPTH_PRIOR=range:TAU_TAIL:lo, range:F_TAIL:hi, ...) and the fit to groups with >= 2 transits only
# (EXOMOONS_DEPTH_PRIOR=n2: TESS 13 % at 0.068; Kepler 2.1 % at 0.29). "gauss", a single Gaussian, is kept only to
# reproduce depth_rerun_survivors_gauss.csv: the measured depths reject it (ln L 226 / 374 lower; it predicts 0.3 %
# of groups beyond 3 sigma where 1.6 % are).
TAUS = {"tess": dict(TAU0=0.0056, EPS=0.073, TAU_QLP=0.0194, F_TAIL=0.041, TAU_TAIL=0.248),
        "kepler": dict(TAU0=0.0082, EPS=0.406, TAU_QLP=0.0194, F_TAIL=0.056, TAU_TAIL=0.260)}
TAUS_ALT = {"gauss": {"tess": dict(TAU0=0.0186, EPS=0.061, TAU_QLP=0.0445, F_TAIL=0.0, TAU_TAIL=0.0),
                      "kepler": dict(TAU0=0.0398, EPS=0.344, TAU_QLP=0.0445, F_TAIL=0.0, TAU_TAIL=0.0)},
            "n2": {"tess": dict(TAU0=0.0031, EPS=0.060, TAU_QLP=0.0, F_TAIL=0.130, TAU_TAIL=0.068),
                   "kepler": dict(TAU0=0.0059, EPS=0.390, TAU_QLP=0.0194, F_TAIL=0.021, TAU_TAIL=0.289)}}
# CoRoT (EXOMOONS_RUN=corot): too few stars have more than one long run to calibrate a prior of its own; Kepler's
# values are used (its groups are also fixed apertures held for months, with contamination from a catalog)
TAUS["corot"] = TAUS["kepler"]
for _alt in TAUS_ALT.values():
    _alt["corot"] = _alt["kepler"]
# JWST (EXOMOONS_RUN=jwst): a group is one visit. Calibrated with scripts/depth_scatter.py (siblings masked) on the
# visits of planets seen at least twice in one instrument mode (49 planet-modes, 158 visits; results_jwst/
# depth_scatter_groups_mode.csv): visits of different modes are put on one depth by jwst.mode_correct, and the
# depths of a mode's only visit are then forced to agree. Mixture: core 0.31 %, tail 30 % of visits at 10 % (spot
# crossings and unocculted spots of active M dwarfs, flares, partly covered transits); no crowding term (JWST's
# apertures resolve neighbours). The single Gaussian (4.0 %) fits worse by 95 in ln L.
TAUS["jwst"] = dict(TAU0=0.0031, EPS=0.0, TAU_QLP=0.0, F_TAIL=0.30, TAU_TAIL=0.100)
TAUS_ALT["gauss"]["jwst"] = dict(TAU0=0.0397, EPS=0.0, TAU_QLP=0.0, F_TAIL=0.0, TAU_TAIL=0.0)
TAUS_ALT["n2"]["jwst"] = TAUS["jwst"]


def group_taus(lcd, keep=None, mission=None):
    """{group label: (core width, tail width, tail weight)} for the groups of a light curve (keep: the points used)"""
    import os
    from .config import DEPTH_CALIBRATION, MISSION
    alt = os.environ.get("EXOMOONS_DEPTH_PRIOR", "")
    # read at call time: drivers (tess_shortlist_followup.py) set EXOMOONS_DEPTH_CALIBRATION after importing config
    calibration = os.environ.get("EXOMOONS_DEPTH_CALIBRATION") or DEPTH_CALIBRATION
    if alt.startswith("range:") or calibration:
        import json
        from pathlib import Path
        from .config import RESULTS
        priors = json.loads(Path(calibration or RESULTS / "depth_prior_range.json").read_text())
        if alt.startswith("range:"):
            _, pname, side = alt.split(":")
            par = priors[pname][side]
        else:
            par = priors[alt or "best"]
    else:
        par = (TAUS_ALT[alt] if alt else TAUS)[mission or MISSION]
    keep = np.ones(len(lcd.time), bool) if keep is None else keep
    prod = dict(lcd.meta.get("sectors", []))
    crowd = lcd.meta.get("crowdsap", {})
    out = {}
    for s, c in set(zip(lcd.sector[keep].astype(int), lcd.cadence_s[keep].astype(int))):
        cs = float(crowd.get(int(s), np.nan))
        if prod.get(int(s)) == "QLP":
            core = par["TAU_QLP"]
        elif np.isfinite(cs) and cs > 0:
            core = float(np.hypot(par["TAU0"], par["EPS"] * (1 - min(cs, 1.0)) / cs))
        else:
            core = par["TAU0"]
        out[group_label([s], [c])[0]] = (core, float(np.hypot(core, par["TAU_TAIL"])), par["F_TAIL"])
    return out


def _prec(tau):
    tau = np.asarray(tau, float)
    return np.where(tau > 0, 1.0 / np.where(tau > 0, tau, 1.0) ** 2, FIXED)


def likelihood(time, flux, err, epoch_distance, supersampling_factor, groups, taus):
    """A pandoramoon Likelihood with depth groups: groups = a label of every output cadence, taus = {label: prior
    width of the depth factor (0 = held fixed), or (core width, tail width, tail weight)}"""
    like = pandora.Likelihood(time, flux, err, epoch_distance=epoch_distance,
                              supersampling_factor=supersampling_factor)
    labels = sorted(set(groups))
    idx = {k: i for i, k in enumerate(labels)}
    par = np.array([tuple(taus[k]) if np.ndim(taus[k]) else (float(taus[k]), 0.0, 0.0) for k in labels], float)
    like.depth = dict(grp=np.array([idx[k] for k in groups], dtype=np.int64), ng=len(labels), labels=labels,
                      tau=par[:, 0], tau2=par[:, 1], f2=np.ascontiguousarray(par[:, 2]),
                      prec=_prec(par[:, 0]), prec2=_prec(par[:, 1]))
    return like


def loglike(like, params):
    """The marginal log-likelihood at a parameter dict (for tests): -chi2/2 with the depth factors integrated out"""
    dep = like.depth
    _, S2, S1 = _sums(like, _model_flux0(like, params))
    return -0.5 * (like.chi2_flat + float(_marginal_chi2(S2, S1, dep["prec"], dep["prec2"], dep["f2"])))
