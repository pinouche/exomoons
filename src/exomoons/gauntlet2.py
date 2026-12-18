"""Second-generation screening ("v2"), added 2026-12-02 after an audit of which tests discard injected moons.

The audit (end-to-end injections of both reference runs, hosts whose light curve already triggers without a moon
left out) found that the screening loses real moons mainly in three places: Pandora's first-look epoch jackknife
(Delta chi^2 without the strongest transit >= 18, whatever the transits' information; TESS: 35 injected moons with
ln B >= 3 never became candidates), the refits without the strongest one or two transits, and the aligned test
(every transit moved onto the linear ephemeris by its own, mostly noisy, O-C). v2 replaces them and adds two tests
aimed at the false signals that keep surviving:

consistency  the moon's best fit predicts how much Delta chi^2 each transit, and each Kepler season / TESS sector,
             should give: exp_e = sum w (f_moon - f_planet)^2. For data drawn from that model the measured
             obs_e = sum w [(d - f_planet)^2 - (d - f_moon)^2] equals exp_e + 2 sum w n (f_moon - f_planet), so
             obs_e - exp_e has mean zero and variance 4 exp_e for fixed templates and independent
             errors of known variance. After fitting and selection these are empirical scores. A feature of one transit or one season gives obs >> exp
             there and obs < exp (often < 0) elsewhere. Transits with better data are *expected* to dominate, which
             the jackknife's fixed threshold cannot know. Replaces the first-look jackknife (detection), drop1,
             drop2 and the aligned test's refit without its strongest transit.
bump         a dip at the same place in every transit (a shifted copy of the planet's own transit, free depth and
             offset) fitted to the planet-only residuals: when it gives as much Delta chi^2 as the moon, the "moon" is
             a repeated transit-shape error (real signals fit moons locked to the planet 32-46 % of the time,
             injected moons 11 %).
aligned_s    the aligned massless-moon test with each transit's O-C and duration stretch shrunk toward a smooth TTV
             model (linear, quadratic or one sinusoid, chosen by BIC) by its significance (DerSimonian-Laird
             between-transit variance): planet-planet TTVs are still removed, timing noise no longer smears the moon.
cap          Pandora's test with the moon's density capped at RHO_CAP (Kipping et al. 2022): Pandora's prior lets a
             moon weigh up to half the nominal planet mass regardless of radius; signals that need an impossibly dense moon
             (KOI-2768.02 1,900 g/cc, KOI-2613.01 1,100, KOI-2691.01 500, HD 332231 b) lose their evidence.

flags_v2 applies the v2 rules to a screening record (the same records vet.flags reads).
"""
import hashlib
import json
import math
import os
import warnings

import numpy as np
from numba import njit

from . import depthfit  # noqa: F401 - its pandoramoon patch must be installed before ours (see _CapModel)
from . import transit as tr
from .config import MISSION, RESULTS, RUN

import pandoramoon.search as _psearch
from pandoramoon.sampling import LOGZERO, _loglike, _theta

# ------------------------------------------------------------------------------------------------ settings
E_MIN = 9.0         # expected Delta chi^2 outside the strongest transit below which the moon cannot be confirmed
EXP_MIN_TERM = 0.1  # transits / groups expecting less Delta chi^2 than this carry no information: left out of q
RHO_CAP = 20000.0   # kg / m^3 (20 g / cm^3)
V2_CALIBRATION = RESULTS / "v2" / "calibration_v2.json"

# Experimental values before calibration on clean-host injected moons (scripts/gauntlet_v2_calibrate.py).
_CALIBRATION_DEFAULTS = dict(
    Z_REST_MIN=-3.0,   # (obs - exp) / (2 sqrt(exp)) of all transits but the strongest
    P_GROUP_MIN=1e-3,  # chi^2 probability over seasons / sectors after dividing Q_group by GROUP_SCALE
    P_EPOCH_MIN=0.0,   # epoch probability cutoff (0 disables rejection)
    GROUP_SCALE=1.0,
    BUMP_MAX=0.8,      # bump Delta chi^2 / moon Delta chi^2 above which a repeated shape error is flagged
    # Variance 4 S2 exp + K^2 exp^2 accounts for noise beyond white and fractional mismatch in the first-look fit.
    S2_EPOCH=1.0, K_EPOCH=0.0, S2_GROUP=1.0, K_GROUP=0.0,
)


def _read_v2_rules(path):
    try:
        rules = json.loads(path.read_text())
    except FileNotFoundError as e:
        if os.environ.get("EXOMOONS_V2_ALLOW_DEFAULTS") == "1":
            return None
        raise FileNotFoundError(
            f"Missing v2 screening rules at {path}. Provide the rule file or set "
            "EXOMOONS_V2_ALLOW_DEFAULTS=1 to use experimental defaults for missing files."
        ) from e
    except ValueError as e:
        raise ValueError(f"Invalid v2 screening rules at {path}: {e}") from e
    if not isinstance(rules, dict):
        raise ValueError(f"Invalid v2 screening rules at {path}: expected a JSON object")
    return rules


def load_calibration(calibration=None):
    """Apply explicit calibration values or read the run's calibration file."""
    global Z_REST_MIN, P_GROUP_MIN, P_EPOCH_MIN, GROUP_SCALE, BUMP_MAX, S2_EPOCH, K_EPOCH, S2_GROUP, K_GROUP
    from_file = calibration is None
    if from_file:
        calibration = _read_v2_rules(V2_CALIBRATION)
    if calibration is None:
        calibration = _CALIBRATION_DEFAULTS
    values = {}
    for key in _CALIBRATION_DEFAULTS:
        try:
            raw = calibration[key]
            value = float(raw)
            if isinstance(raw, bool) or not math.isfinite(value):
                raise ValueError(key)
        except (KeyError, TypeError, ValueError, OverflowError) as e:
            raise ValueError(f"Invalid v2 calibration at {V2_CALIBRATION}: {key} must be a finite number") from e
        if (key in ("P_GROUP_MIN", "P_EPOCH_MIN") and not 0 <= value <= 1
                or key in ("GROUP_SCALE", "S2_EPOCH", "S2_GROUP") and value <= 0
                or key in ("K_EPOCH", "K_GROUP", "BUMP_MAX") and value < 0):
            raise ValueError(f"Invalid v2 calibration: {key} out of range")
        values[key] = value
    for key, expected in dict(run=RUN, mission=MISSION, E_MIN=E_MIN, EXP_MIN_TERM=EXP_MIN_TERM).items():
        if key in calibration and calibration[key] != expected:
            raise ValueError(f"Incompatible v2 calibration: {key} must equal {expected}")
    if from_file and calibration is not _CALIBRATION_DEFAULTS:
        # Legacy reference files predate run metadata. Accept only the known run-specific snapshots.
        legacy = {"all2_rerun": "988eaa7668f2f84cd8870f0a4bd0c24b95419182f62601cab1c16db70fae52d9",
                  "kepler2_rerun": "2ffa9ac68b631d8dc98b38459937037457adf9f8311cdf114d152d2f7912850c"}
        if not {"mission", "run", "E_MIN", "EXP_MIN_TERM"} <= calibration.keys():
            if hashlib.sha256(V2_CALIBRATION.read_bytes()).hexdigest() != legacy.get(RUN):
                raise ValueError("Unbound v2 calibration: regenerate with run and mission metadata")
    Z_REST_MIN = values["Z_REST_MIN"]
    P_GROUP_MIN, P_EPOCH_MIN = values["P_GROUP_MIN"], values["P_EPOCH_MIN"]
    GROUP_SCALE, BUMP_MAX = values["GROUP_SCALE"], values["BUMP_MAX"]
    S2_EPOCH, K_EPOCH = values["S2_EPOCH"], values["K_EPOCH"]
    S2_GROUP, K_GROUP = values["S2_GROUP"], values["K_GROUP"]


load_calibration()

# Phase-4 decisions: which v2 tests reject (all on = v2 as built). RESULTS/v2/decisions_v2.json {"on": {...}} switches
# development switches chosen using injection losses and planet-only controls, including documented exceptions.
# EXOMOONS_V2_DECISIONS=0 ignores the file (v2 as built).
ON = dict(z=True, group=True, epoch=True, bump=True, aligned_s=True, als_cons=True, cap=True)
V2_DECISIONS = RESULTS / "v2" / "decisions_v2.json"


def set_decisions(on=None):
    """Apply a decisions dict; None loads the file and {} explicitly enables all tests."""
    decisions = dict.fromkeys(ON, True)
    if on is None:
        rules = None if os.environ.get("EXOMOONS_V2_DECISIONS") == "0" else _read_v2_rules(V2_DECISIONS)
        if rules is not None:
            on = rules.get("on")
            if not isinstance(on, dict) or any(not isinstance(on.get(key), bool) for key in decisions):
                raise ValueError(f"Invalid v2 decisions at {V2_DECISIONS}: 'on' must specify a boolean for every test")
            if rules.get("run", RUN) != RUN or rules.get("mission", MISSION) != MISSION:
                raise ValueError("Incompatible v2 decisions for this run")
            if not V2_CALIBRATION.exists():
                raise ValueError("Decisions require a matching v2 calibration")
            digest = hashlib.sha256(V2_CALIBRATION.read_bytes()).hexdigest()
            legacy = hashlib.sha256(V2_DECISIONS.read_bytes()).hexdigest() == (
                "e0d128ab2612cdf90a86014bffb10bc32883463fa690e207ebd978665f6bbd83")
            if rules.get("calibration_sha256") != digest and not (
                    legacy and "run" not in json.loads(V2_CALIBRATION.read_text())):
                raise ValueError("Invalid v2 decisions: bind calibration_sha256 to this calibration")
    if on is not None:
        decisions.update({key: bool(value) for key, value in on.items() if key in ON})
    ON.update(decisions)


set_decisions()


def rule_version():
    """Identify the v2 rules and the effective calibration and decision settings."""
    settings = (E_MIN, Z_REST_MIN, P_GROUP_MIN, P_EPOCH_MIN, GROUP_SCALE, BUMP_MAX,
                S2_EPOCH, K_EPOCH, S2_GROUP, K_GROUP, EXP_MIN_TERM, RHO_CAP, ON)
    digest = hashlib.sha256(json.dumps(settings, sort_keys=True).encode()).hexdigest()
    return f"v2:{digest}"


def confirmed_pids():
    """The run's confirmed planets: the v2 study (injection hosts, calibration, real signals, controls) uses only these.
    Kepler: catalogue_status.csv status "confirmed" (scripts/kepler_catalogue_status.py: koi_disposition CONFIRMED or in
    pscomppars, contested ones included and flagged there). TESS: planets.csv disposition with CONFIRMED (pscomppars) or
    the TFOPWG's CP / KP."""
    import pandas as pd
    if (RESULTS / "catalogue_status.csv").exists():
        c = pd.read_csv(RESULTS / "catalogue_status.csv")
        return set(c.loc[c.status == "confirmed", "pid"])
    p = pd.read_csv(RESULTS / "planets.csv", low_memory=False)
    d = p["disp"].astype(str)
    return set(p.loc[d.str.contains("CONFIRMED") | d.isin(["CP", "KP"]), "pid"])


# ------------------------------------------------------------------------------------------------ groups
def group_of(sector):
    """Kepler: the season (the quarters with the same CCD position: Q1/5/9/13/17, 2/6/..., ...; Q0 with Q1);
    TESS, CoRoT, JWST: the sector / run / visit itself."""
    s = np.asarray(sector).astype(int)
    if MISSION == "kepler":
        return np.where(s == 0, 1, s % 4)
    return s


# ------------------------------------------------------------------------------------------------ likelihood
def window_likelihood(c, sel=None, wide=None, time_map=None, prep_kw=None):
    """The search's detrended fit windows and Pandora likelihood of one planet (as search.analyse_planet builds them),
    with the group (group_of) of every output cadence. wide: planet priors widened (None: as the screening does,
    when the search's fit hit a planet prior edge). time_map: function of the window times (alignment)."""
    import pandoramoon as pandora
    from . import search
    p, g, lcd, keep = c["p"], c["g"], c["lcd"], c["keep"]
    t, sector, cad = lcd.time[keep], lcd.sector[keep], lcd.cadence_s[keep]
    if wide is None:
        from .vet import PLANET_EDGE
        wide = PLANET_EDGE in " | ".join((c.get("extra") or {}).get("det_warnings", []) or [])
    priors, _, T0ref = search.planet_priors(p, g, t, wide=wide)
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lcp = pandora.prepare_lightcurve(t, lcd.flux[keep], t0=T0ref, period=g["P"], duration=g["T14"],
                                         priors=priors, **search.prep_kw_for(p, g, priors, prep_kw))
    if time_map is not None:
        lcp = dict(lcp, time=time_map(lcp["time"]))
    like = search.planet_likelihood(lcp, cad, sector, g["P"], sel=sel)
    grp = group_of(sector[lcp["in_window"]])
    if sel is not None:
        grp = grp[sel]
    return like, lcp, priors, grp, T0ref


# ------------------------------------------------------------------------------------------------ consistency
def consistency(like, best_moon, best_planet, grp):
    """Measured vs expected Delta chi^2 per transit and per group (season / sector) at the two best fits.
    Returns a flat dict (cons_*) and the per-epoch arrays as strings."""
    from pandoramoon.search import cadence_times, model_flux
    from scipy.stats import chi2
    tc = cadence_times(like)
    fm, fp = model_flux(like, best_moon), model_flux(like, best_planet)
    w, d = like.inv_var, like.data
    ok = w > 0
    t0 = best_planet["t0_bary"] + best_planet["t0_bary_offset"]
    ep = np.round((tc - t0) / best_planet["per_bary"]).astype(int)
    obs_c = w * ((d - fp) ** 2 - (d - fm) ** 2)
    exp_c = w * (fm - fp) ** 2
    epochs = np.unique(ep[ok])
    if len(epochs) == 0:
        return dict(cons_n_epochs=0)
    idx = np.searchsorted(epochs, ep[ok])
    obs_e = np.bincount(idx, weights=obs_c[ok], minlength=len(epochs))
    exp_e = np.bincount(idx, weights=exp_c[ok], minlength=len(epochs))
    g_ok = np.asarray(grp)[ok]
    lab_e = np.array([np.bincount(g_ok[idx == i] - g_ok.min()).argmax() + g_ok.min() for i in range(len(epochs))])
    out = dict(cons_n_epochs=int(len(epochs)), cons_obs=float(obs_e.sum()), cons_exp=float(exp_e.sum()))
    k = int(np.argmax(obs_e))
    rest = np.arange(len(epochs)) != k
    obs_r, exp_r = float(obs_e[rest].sum()), float(exp_e[rest].sum())
    out.update(cons_top_epoch=int(epochs[k]), cons_obs_top=float(obs_e[k]), cons_exp_top=float(exp_e[k]),
               cons_obs_rest=obs_r, cons_exp_rest=exp_r,
               cons_z_rest=(obs_r - exp_r) / (2 * math.sqrt(exp_r)) if exp_r > 0 else np.nan)
    use = exp_e > 1e-9
    q_ep = float(np.sum((obs_e[use] - exp_e[use]) ** 2 / (4 * exp_e[use])))
    out.update(cons_q_epoch=q_ep, cons_dof_epoch=int(use.sum()))
    # groups
    labs = np.unique(lab_e)
    og = np.array([obs_e[lab_e == L].sum() for L in labs])
    eg = np.array([exp_e[lab_e == L].sum() for L in labs])
    use = eg > 1e-9
    q_g = float(np.sum((og[use] - eg[use]) ** 2 / (4 * eg[use])))
    out.update(cons_n_groups=int(use.sum()), cons_q_group=q_g,
               cons_groups=" ".join(f"{L}:{o:.17g}/{e:.17g}" for L, o, e in zip(labs, og, eg)))
    if use.sum() >= 2:
        kg = int(np.argmax(np.where(use, og, -np.inf)))
        rg = use & (np.arange(len(labs)) != kg)
        o2, e2 = float(og[rg].sum()), float(eg[rg].sum())
        out.update(cons_top_group=int(labs[kg]), cons_z_rest_group=(o2 - e2) / (2 * math.sqrt(e2)) if e2 > 0 else np.nan,
                   cons_exp_rest_group=e2)
    out["cons_epochs"] = " ".join(f"{e}:{o:.17g}/{x:.17g}" for e, o, x in zip(epochs, obs_e, exp_e))
    out["cons_p_group_raw"] = float(chi2.sf(q_g, max(int(use.sum()) - 1, 1))) if use.sum() >= 2 else np.nan
    return out


def _pairs(s):
    """'label:obs/exp ...' (cons_epochs / cons_groups) -> (obs, exp) arrays"""
    if not isinstance(s, str) or not s.strip():
        return None
    try:
        labels = [x.rsplit(":", 1)[0] for x in s.split()]
        a = np.array([[float(v) for v in x.rsplit(":", 1)[1].split("/")] for x in s.split()])
    except (ValueError, IndexError):
        return None
    if len(set(labels)) != len(labels) or a.shape[1] != 2 or not np.isfinite(a).all() or (a[:, 1] < 0).any():
        return None
    return a[:, 0], a[:, 1]


def noise_stats(r, prefix="cons", s2e=None, ke=None, s2g=None, kg=None):
    """z_rest, q_epoch / dof and q_group / n_groups of a consistency dict under the noise model (variance
    4 S2 exp + K^2 exp^2), recomputed from its per-transit and per-group strings; the stored white-noise values when
    the strings are missing"""
    s2e = S2_EPOCH if s2e is None else s2e
    ke = K_EPOCH if ke is None else ke
    s2g = S2_GROUP if s2g is None else s2g
    kg = K_GROUP if kg is None else kg
    out = {k: _num(r.get(f"{prefix}_{k}")) for k in ["z_rest", "q_epoch", "dof_epoch", "q_group", "n_groups",
                                                      "exp_rest", "exp_rest_group"]}
    ep = _pairs(r.get(f"{prefix}_epochs"))
    if ep is not None and len(ep[0]):
        o, e = ep
        k = int(np.argmax(o))
        rest = np.arange(len(o)) != k
        er = float(e[rest].sum())
        v = 4 * s2e * er + ke * ke * float(np.sum(e[rest] ** 2))
        out["z_rest"] = (float(o[rest].sum()) - er) / math.sqrt(v) if v > 0 else np.nan
        u = e >= EXP_MIN_TERM
        out["q_epoch"] = float(np.sum((o[u] - e[u]) ** 2 / (4 * s2e * e[u] + ke * ke * e[u] ** 2)))
        out["dof_epoch"] = int(u.sum())
    gr = _pairs(r.get(f"{prefix}_groups"))
    if gr is not None and len(gr[0]):
        o, e = gr
        u = e >= EXP_MIN_TERM
        out["q_group"] = float(np.sum((o[u] - e[u]) ** 2 / (4 * s2g * e[u] + kg * kg * e[u] ** 2)))
        out["n_groups"] = int(u.sum())
    return out


def consistency_verdict(r, prefix="cons"):
    """'reject', 'untestable' or 'pass' from a consistency dict (keys prefix_*)."""
    from scipy.stats import chi2
    ns = noise_stats(r, prefix)
    g = lambda k: ns[k] if k in ns else _num(r.get(f"{prefix}_{k}"))  # noqa: E731
    if not np.isfinite(g("n_epochs")) or g("n_epochs") < 1:
        return "untestable"
    exp_rest = g("exp_rest")
    zr = g("z_rest")
    for suffix in ("epochs", "groups"):
        raw = r.get(f"{prefix}_{suffix}")
        if isinstance(raw, str) and (suffix == "epochs" or ON["group"]):
            pairs = _pairs(raw)
            if pairs is None or (suffix == "epochs" and len(pairs[0]) != g("n_epochs")):
                return "untestable"
    if ON["z"] and np.isfinite(exp_rest) and exp_rest >= E_MIN and np.isfinite(zr) and zr < Z_REST_MIN:
        return "reject"
    ng = g("n_groups")
    if ON["group"] and np.isfinite(ng) and ng >= 2 and np.isfinite(g("exp_rest_group")) and g("exp_rest_group") >= E_MIN:
        p = float(chi2.sf(g("q_group") / GROUP_SCALE, ng - 1))
        if p < P_GROUP_MIN:
            return "reject"
    if not (np.isfinite(exp_rest) and exp_rest >= E_MIN):
        return "untestable"
    dof = g("dof_epoch")
    if ON["epoch"] and P_EPOCH_MIN > 0:
        if not (np.isfinite(dof) and dof >= 2 and dof <= g("n_epochs")
                and np.isfinite(g("q_epoch")) and g("q_epoch") >= 0):
            return "untestable"
        if float(chi2.sf(g("q_epoch"), dof - 1)) < P_EPOCH_MIN:
            return "reject"
    if ON["z"] and not np.isfinite(zr):
        return "untestable"
    if ON["group"] and (not np.isfinite(ng) or (ng >= 2 and (
            not np.isfinite(g("exp_rest_group")) or not np.isfinite(g("q_group")) or g("q_group") < 0))):
        return "untestable"
    return "pass"


# ------------------------------------------------------------------------------------------------ static bump
def static_bump(like, best_planet, best_moon, half_window, T14, step=None):
    """Largest Delta chi^2 of 'planet-only + the same dip in every transit' over the planet-only best fit: the dip is
    a copy of the planet's own transit shifted by dt (|dt| <= half_window - T14 / 2), depth free (>= 0)."""
    from pandoramoon.search import model_flux
    base = model_flux(like, best_planet)
    w = like.inv_var
    r = like.data - base
    dmoon = float(np.sum(w * ((like.data - base) ** 2 - (like.data - model_flux(like, best_moon)) ** 2)))
    lim = max(half_window - 0.5 * T14, 0.25 * T14)
    step = step or T14 / 8
    best, best_dt = 0.0, np.nan
    for dt in np.arange(-lim, lim + 1e-12, step):
        b = 1.0 - model_flux(like, dict(best_planet, t0_bary_offset=best_planet["t0_bary_offset"] + dt))
        bb = float(np.sum(w * b * b))
        if bb <= 0:
            continue
        num = float(np.sum(w * (-r) * b))
        if num > 0 and num * num / bb > best:
            best, best_dt = num * num / bb, float(dt)
    return dict(bump_dchi2=best, bump_dt_t14=best_dt / T14 if np.isfinite(best_dt) else np.nan, moon_dchi2=dmoon,
                bump_ratio=best / dmoon if dmoon > 0 else np.nan)


# ------------------------------------------------------------------------------------------------ density cap
@njit(cache=True)
def _loglike_cap(u, D):
    """pandoramoon.sampling._loglike with moons denser than D[24] kg / m^3 outside the prior"""
    th, lw = _theta(u, D)
    if not lw > LOGZERO:
        return LOGZERO
    r = th[12] * th[2]
    if th[19] > D[24] * 4.1887902047863905 * r * r * r:
        return LOGZERO
    return _loglike(u, D)


_Base = _psearch._Model  # depthfit's (imported above), which falls back to pandoramoon's own


class _CapModel(_Base):
    """the current pandoramoon _Model; with like.rho_cap set it samples the planet+moon model with the moon's density
    capped (the prior truncated: the evidence is renormalised by cap_prior_mass outside)"""

    def __init__(self, like, priors, model, moon_phase, ld_correlation):
        super().__init__(like, priors, model, moon_phase, ld_correlation)
        cap = getattr(like, "rho_cap", None)
        if cap is not None and model == "moon":
            if getattr(like, "depth", None) is not None or getattr(like, "gp", None) is not None:
                raise ValueError("the density cap is not combined with depth groups or a GP")
            self.D = self.D + (float(cap),)
            self.ll = _loglike_cap


_psearch._Model = _CapModel


def cap_prior_mass(priors, rho=RHO_CAP):
    """Integrate P(Mmoon <= rho V) under the independent uniform priors.

    Integrate analytically over mass and moon radius, then use one-dimensional
    quadrature over stellar radius. Fixed values are supported as point masses.
    """
    from pandoramoon import Uniform
    from scipy.integrate import quad

    def bounds(p):
        if isinstance(p, Uniform):
            return p.lo, p.hi
        if not isinstance(p, (float, int, np.number)):
            raise ValueError("density cap requires independent uniform or fixed priors")
        return float(p), float(p)

    r0, r1 = bounds(priors["r_moon"])
    m0, m1 = bounds(priors["M_moon"])
    s0, s1 = bounds(priors["R_star"])
    if rho <= 0 or s0 <= 0 or r0 < 0 or m0 < 0:
        raise ValueError("invalid density prior")
    scale = 4 * math.pi * rho / 3

    def retained(star):
        a = scale * star**3
        if r0 == r1:
            if m0 == m1:
                return float(m0 <= a * r0**3)
            return float(np.clip((a * r0**3 - m0) / (m1 - m0), 0, 1))
        lo, hi = [min(r1, max(r0, (m/a)**(1/3))) for m in (m0, m1)]
        total = r1 - hi
        if hi > lo:
            total += (a * (hi**4 - lo**4) / 4 - m0 * (hi - lo)) / (m1 - m0)
        return total / (r1 - r0)

    if s0 == s1:
        return retained(s0)
    points = [(m/scale)**(1/3)/r for m in (m0, m1) for r in (r0, r1) if r > 0]
    return quad(retained, s0, s1, points=[s for s in points if s0 < s < s1])[0] / (s1 - s0)


def cap_detect(c):
    """The adapter normalizes sampled evidence before restoring contact-only prior mass."""
    from . import search

    try:
        like, lcp, priors, grp, _ = window_likelihood(c)
        like.rho_cap = RHO_CAP
        det = search.detect_screen(like, priors, need="dlnz", min_dlnz=3.0)
    except (IndexError, RuntimeError, ValueError) as e:
        return {"dlnz_cap": np.nan, "error_cap": f"{type(e).__name__}: {e}"}
    out = {"dlnz_cap": float(det["dlnz"]), "cap_ln_prior_mass": det["cap_ln_prior_mass"]}
    if det.get("dlnz_runs"):
        out["runs_cap"] = " ".join(f"{x:.17g}" for x in det["dlnz_runs"])
    if det["best"]["moon"]:
        cs = consistency(like, det["best"]["moon"], det["best"]["planet"], grp)
        out.update({k.replace("cons_", "cap_cons_"): v for k, v in cs.items()})
    return out


# ------------------------------------------------------------------------------------------------ alignment
def _calibrated_scale(key="c_ttv"):
    value = float(json.loads((RESULTS / "calibration.json").read_text())[key])
    if not math.isfinite(value) or value <= 0:
        raise ValueError(f"Invalid alignment variance scale {key}")
    return value


def smooth_ttv(ep, oc, sig, *, return_design=False):
    """The smooth TTV model of a planet's O-C (linear ephemeris already removed): none, quadratic or one sinusoid
    (frequency on a grid in cycles per epoch), whichever has the lowest BIC. Returns (name, function of epoch)."""
    ep, oc, sig = (np.asarray(x, float) for x in (ep, oc, sig))
    n = len(ep)
    w = sig ** -2

    def lsq(A):
        Aw = A * np.sqrt(w)[:, None]
        coef, *_ = np.linalg.lstsq(Aw, oc * np.sqrt(w), rcond=None)
        return coef, float(np.sum(w * (oc - A @ coef) ** 2))
    one = np.ones(n)
    baseline = np.column_stack((one, ep))
    coef, c2 = lsq(baseline)
    best = ("linear", lambda e, c=coef: c[0] + c[1] * np.asarray(e, float), c2, baseline)
    if n >= 5:
        A = np.vstack([one, ep, ep ** 2]).T
        coef, c2 = lsq(A)
        bic = c2 + 1 * math.log(n)
        if bic < best[2]:
            best = ("quadratic", lambda e, c=coef: c[0] + c[1] * np.asarray(e, float) + c[2] * np.asarray(e, float) ** 2,
                    bic, A)
    if n >= 7:
        span = max(ep.max() - ep.min(), 1.0)
        freqs = np.linspace(0.5 / span, 0.5, 400)
        top = None
        for f in freqs:
            A = np.vstack([one, ep, np.sin(2 * np.pi * f * ep), np.cos(2 * np.pi * f * ep)]).T
            coef, c2 = lsq(A)
            if top is None or c2 < top[1]:
                top = (f, c2, coef, A)
        f, c2, coef, A = top
        bic = c2 + 3 * math.log(n)
        if bic < best[2]:
            best = ("sinusoid", lambda e, c=coef, f=f: (c[0] + c[1] * np.asarray(e, float)
                                                        + c[2] * np.sin(2 * np.pi * f * np.asarray(e, float))
                                                        + c[3] * np.cos(2 * np.pi * f * np.asarray(e, float))), bic, A)
    return (best[0], best[1], best[3]) if return_design else best[:2]


def _dl_tau2(r, s, design=None):
    """Moment estimate conditional on the selected weighted design, not a frequency-search correction."""
    w = s ** -2
    if design is None:
        design = np.ones((len(r), 1))
    X = design / s[:, None]
    U, _, _ = np.linalg.svd(X, full_matrices=False)
    rank = np.linalg.matrix_rank(X) if X.shape[1] else 0
    basis = U[:, :rank]
    residual = r / s
    residual = residual - basis @ (basis.T @ residual)
    den = float(w @ (1 - np.sum(basis ** 2, axis=1)))
    if rank >= len(r) or den <= 0:
        return 0.0
    return max(0.0, (float(residual @ residual) - (len(r) - rank)) / den)


def shrunk_alignment(trans, row, T14, edge=1.1):
    """(time map, summary): every transit moved by the smooth TTV model plus its own O-C residual shrunk by
    tau^2 / (tau^2 + sigma^2), its in-transit part scaled by its duration stretch shrunk toward 1 the same way
    (errors with the run's timing calibration). Transits without a good fit follow the smooth model."""
    T0, P = _num(row.get("T0_lin")), _num(row.get("P_lin"))
    ident = (lambda t: np.asarray(t, float)), dict(align_model="none", align_n=0)
    if not (np.isfinite(T0) and np.isfinite(P) and P > 0) or trans is None or len(trans) == 0:
        return ident
    gd = trans[trans["good"].eq(True) & np.isfinite(trans.epoch) & np.isfinite(trans.Tc) & np.isfinite(trans.Tc_err)
               & (trans.Tc_err > 0)].copy()
    if len(gd) < 3:
        return ident
    scale = math.sqrt(max(_calibrated_scale(), 1e-6))
    e = gd.epoch.to_numpy(float)
    oc = gd.Tc.to_numpy(float) - (T0 + e * P)
    sig = gd.Tc_err.to_numpy(float) * scale
    name, m, design = smooth_ttv(e, oc, sig, return_design=True)
    res = oc - m(e)
    tau2 = _dl_tau2(res, sig, design)
    shift = dict(zip(e.astype(int), m(e) + res * tau2 / (tau2 + sig ** 2)))
    s = gd.s.to_numpy(float)
    ss = gd.s_err.to_numpy(float) * math.sqrt(_calibrated_scale("c_tdv")) if "s_err" in gd else np.full(len(gd), np.inf)
    okd = np.isfinite(s) & (s > 0) & np.isfinite(ss) & (ss > 0)
    stretch = {}
    if okd.sum() >= 3:
        t2s = _dl_tau2(s[okd] - 1.0, ss[okd], np.empty((int(okd.sum()), 0)))
        stretch = dict(zip(e[okd].astype(int), 1.0 + (s[okd] - 1.0) * t2s / (t2s + ss[okd] ** 2)))
    h = 0.5 * edge * T14

    def fmap(tw):
        out = np.array(tw, dtype=float)
        ep = np.round((out - T0) / P).astype(int)
        for n in np.unique(ep):
            sel = ep == n
            dt = shift.get(int(n), float(m(np.array([n]))[0]))
            st = stretch.get(int(n), 1.0)
            u = out[sel] - (T0 + n * P + dt)
            u = np.where(np.abs(u) <= h, u / st, np.sign(u) * (h / st + np.abs(u) - h))
            out[sel] = T0 + n * P + u
        return out
    summ = dict(align_model=name, align_n=int(len(gd)), align_tau_min=1440 * math.sqrt(tau2),
                align_shrink_med=float(np.median(tau2 / (tau2 + sig ** 2))),
                align_smooth_rms_min=float(1440 * np.std(m(e))))
    return fmap, summ


def aligned_shrunk(c):
    """The aligned massless-moon test (vet._massless_moon) with shrunk_alignment, judged by ln B >= 3 and the
    consistency of its own best fit (in place of the jackknife and the refit without the strongest transit)."""
    import pandoramoon as pandora
    from . import search
    from .vet import LIGHT_MASS_FRACTION
    summ = {}
    try:
        fmap, summ = shrunk_alignment(c["trans"], c["row"], c["g"]["T14"])
        if not summ["align_n"]:
            return dict(summ, dlnz_aligned_s=np.nan, error_aligned_s="insufficient good timing measurements")
        like, lcp, priors, grp, _ = window_likelihood(c, time_map=fmap)
        light = dict(priors, M_moon=pandora.Uniform(0.0, LIGHT_MASS_FRACTION * priors["M_planet"].lo))
        det = search.detect_screen(like, light, need="dlnz")
    except (IndexError, RuntimeError, ValueError, KeyError, OSError, TypeError, np.linalg.LinAlgError) as e:
        return {"dlnz_aligned_s": np.nan, "error_aligned_s": f"{type(e).__name__}: {e}", **summ}
    out = {"dlnz_aligned_s": float(det["dlnz"]), **summ}
    if det.get("dlnz_runs"):
        out["runs_aligned_s"] = " ".join(f"{x:.17g}" for x in det["dlnz_runs"])
    cs = consistency(like, det["best"]["moon"], det["best"]["planet"], grp)
    out.update({k.replace("cons_", "als_cons_"): v for k, v in cs.items()})
    return out


# ------------------------------------------------------------------------------------------------ search-fit part
def consist_part(c):
    """Consistency and static bump of the search's own first-look fit (extra.det_best)."""
    best = (c.get("extra") or {}).get("det_best") or {}
    if not best.get("moon") or not best.get("planet"):
        return {"cons_note": "no best fit stored"}
    # A saved best fit was evaluated in the original window, which depends on the mass prior used then.
    halfwidth = _num((c.get("row") or {}).get("fit_halfwidth_d"))
    prep_kw = {"fit_halfwidth": halfwidth} if np.isfinite(halfwidth) and halfwidth > 0 else None
    like, lcp, _, grp, _ = window_likelihood(c, wide=False, prep_kw=prep_kw)
    out = consistency(like, best["moon"], best["planet"], grp)
    out.update(static_bump(like, best["planet"], best["moon"], float(lcp["settings"]["fit_halfwidth"]),
                           float(c["g"]["T14"])))
    return out


V2_PARTS = ["consist", "aligned_s", "cap"]


def part_enabled(part):
    """Whether the current decisions require this screening part."""
    if part == "aligned_s":
        return ON["aligned_s"] or ON["als_cons"]
    if part == "cap":
        return ON["cap"]
    return True


def run_part(part, c):
    """One v2 screening part on a vetting context (vet._context or an end-to-end injection's)."""
    from . import search, vet
    if part == "consist":
        return consist_part(c)
    wide = vet.PLANET_EDGE in " | ".join((c.get("extra") or {}).get("det_warnings", []) or [])
    old, search.FORCE_WIDE = search.FORCE_WIDE, wide
    try:
        if part == "aligned_s":
            return aligned_shrunk(c)
        if part == "cap":
            return cap_detect(c)
    finally:
        search.FORCE_WIDE = old
    raise ValueError(part)


def part_rejects_v2(part, res):
    """Whether a v2 rerun alone already rejects the signal (stops its remaining reruns; same rules as flags_v2)."""
    if part == "consist":
        return bool(res) and "cons_n_epochs" in res and consistency_verdict(res) == "reject"
    if part in ("aligned_s", "cap"):
        flag = _rerun_flag(part, res)
        return bool(flag and not flag.startswith(UNTESTABLE))
    raise ValueError(part)


def with_consistency(df):
    """The search table with the consistency tests of RESULTS/v2/real_consist.csv filled in where the search made
    none (a search run before v2)."""
    path = RESULTS / "v2" / "real_consist.csv"
    if not path.exists():
        return df
    c = __import__("pandas").read_csv(path).set_index("pid", verify_integrity=True)
    if "summary_hash" in df:
        if "summary_hash" not in c:
            return df
        matched = df.set_index("pid").summary_hash.reindex(c.index)
        c = c[matched.notna() & matched.eq(c.summary_hash)]
    df = df.copy()
    have = df["cons_n_epochs"].notna() if "cons_n_epochs" in df else np.zeros(len(df), bool)
    for col in c.columns:
        if not col.startswith(("cons_", "bump_", "moon_dchi2")) or col in ("cons_minutes", "cons_error"):
            continue
        filled = df.pid.map(c[col])
        df[col] = df[col].where(have, filled) if col in df else filled.where(~have)
    return df


# ------------------------------------------------------------------------------------------------ rules
def _num(x, default=np.nan):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return default
    return x if np.isfinite(x) else default


# old flags that v2 replaces
REPLACED = ("Pandora signal vanishes without the strongest transit",
            "Pandora signal vanishes without the two strongest transits",
            "untestable: too few transits to test without the strongest one",
            "no moon transit once each transit's own timing and duration are taken out",
            "moon transit rests on one transit", "untestable: moon transit rests on one transit")
REPLACED_PREFIX = ("untestable: moon transit not testable without its strongest transit",)
UNTESTABLE = "untestable: "
TTV_CONTEXT_REJECTS = True   # known planet-planet TTVs: still rejecting unless the controls say otherwise


def sig_pandora_v2(m):
    """The v2 Pandora channel: ln B >= 3 and the search fit's evidence not inconsistent across transits (in place of
    Pandora's epoch jackknife)."""
    if str(m.get("status")) != "ok" or not np.isfinite(_num(m.get("dlnz"))) or _num(m.get("dlnz")) < 3:
        return False
    if isinstance(m.get("det_skipped"), str) or isinstance(m.get("moon_tests_skipped"), str):
        return False
    return consistency_verdict(m) != "reject"


GATE_FLAG = "Pandora evidence inconsistent across transits (v2 detection)"


def _rerun_flag(part, m):
    """Evidence flag used both at rerun completion and when scoring saved results."""
    if not part_enabled(part):
        return None
    d = _num(m.get(f"dlnz_{part}"))
    if not np.isfinite(d):
        return None
    if part == "cap":
        if d < 3:
            return "no moon of physical density (<= 20 g/cm3)"
    elif d < 3:
        if ON["aligned_s"]:
            return "no moon transit once timing variations beyond noise are aligned out"
    elif ON["als_cons"]:
        verdict = consistency_verdict(m, "als_cons")
        if verdict == "reject":
            return "aligned moon evidence inconsistent across transits"
        if verdict == "untestable":
            return UNTESTABLE + "aligned moon not visible in enough transits besides the strongest"
    return None


def flags_v2(m, *, require_complete=False, differential=False):
    """(rejecting flags, cautions) of a screening record under the v2 rules.

    With require_complete, a surviving record with required reruns listed as cancelled is untestable.

    The Pandora channel is v2's (consistency gate in place of the epoch jackknife). When the current rules see a Pandora
    signal that the gate drops while another channel (TTV / TDV / stacking) carries the signal, Pandora's general flags
    still apply - noise that fools Pandora near the transit also corrupts the timing and stacking measurements (vet
    CHANNEL_FLAGS) - and the gate removes the Pandora channel only (GATE_FLAG, a channel flag): the gate must not exempt a
    signal from the shared tests that reject it under the current rules (2026-12-03: TOI-200.01 survived v2 that way),
    nor from v2's own Pandora tests, which apply wherever the current rules' Pandora tests they replace apply
    (KOI-319.01: aligned_s ln B < 3, survived on its other channel)."""
    from . import vet
    vet.CHANNEL_FLAGS.setdefault(GATE_FLAG, "pandora")
    m = dict(m)
    new = sig_pandora_v2(m)
    old_p = vet._yes(m.get("sig_pandora_old", m.get("sig_pandora")))
    other = any(vet._yes(m.get(k)) for k in ("sig_ttv", "sig_tdv", "sig_ose"))
    if not new and not other:
        why = ("moon evidence inconsistent across transits" if np.isfinite(_num(m.get("dlnz")))
               and _num(m.get("dlnz")) >= 3 and consistency_verdict(m) == "reject" else "no channel")
        return [f"no signal (v2 detection: {why})"], []
    m["sig_pandora"] = new or old_p
    old = vet.flags(m, m, gauntlet="v2")
    f = [x for x in old if x not in REPLACED and not x.startswith(REPLACED_PREFIX)]
    if not TTV_CONTEXT_REJECTS:
        f = [x for x in f if x not in vet.TTV_CONTEXT_FLAGS]
    if old_p and not new:
        f.append(GATE_FLAG)
    if m["sig_pandora"]:  # v2's Pandora tests apply where the current rules' Pandora tests they replace apply
        v = consistency_verdict(m)
        if v == "untestable":
            f.append(UNTESTABLE + "moon not visible in enough transits besides the strongest")
        b = _num(m.get("bump_ratio"))
        if ON["bump"] and not np.isfinite(b) and (require_complete or differential):
            f.append(UNTESTABLE + "missing static bump statistic")
        if ON["bump"] and np.isfinite(b) and b >= BUMP_MAX:
            f.append("a dip at the same place in every transit fits as well as the moon")
        if aligned_flag := _rerun_flag("aligned_s", m):
            f.append(aligned_flag)
        elif part_enabled("aligned_s") and not np.isfinite(_num(m.get("dlnz_aligned_s"))) \
                and isinstance(m.get("error_aligned_s"), str):
            f.append(f"Pandora rerun aligned_s failed: {m['error_aligned_s']}")
        if cap_flag := _rerun_flag("cap", m):
            f.append(cap_flag)
    rej, cau = vet.split_flags(list(dict.fromkeys(f)), m)
    if (require_complete or differential) and not rej and m["sig_pandora"]:
        from .completion import missing_parts
        required = set(vet.pandora_parts(gauntlet="v2")) - {"wing", "light", "consist"}
        if differential:
            required &= {"aligned_s", "cap"}
        missing = missing_parts(m, required)
        if missing:
            rej.append(f"{UNTESTABLE}missing Pandora reruns ({', '.join(missing)})")
    return rej, cau
