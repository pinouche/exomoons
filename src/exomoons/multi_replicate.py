"""Cross-instrument replication of single-instrument moon signals.

A Pandora signal found with instrument A comes with a best-fit moon (radius, mass, orbit). If that moon is real, the
transits observed by any other instrument B contain it too, at orbital phases we cannot predict across the years
between the instruments. The test evaluates A's moon on B's data with the moon's phase marginalised separately at
every B transit:

    ln BF_B = sum_j ln < exp(-dchi2_j(phase) / 2) >_phase,   dchi2_j = chi2(planet + A's moon) - chi2(planet alone)

(B's own planet fit: its depth, limb darkening and ephemeris; the moon's radius scaled by B's planet radius over A's,
so the moon dims as much as the planet in B's band and aperture). The reference distribution simulates A's moon once
per transit at a random phase, with independent Gaussian noise from B's photometric and calibrated timing errors.
The observed data and the simulations use the same phase-marginalised statistic. p_real is the lower-tail Monte
Carlo p-value, including the observed statistic in the rank. B refutes A's moon when B would see it (median injected
ln BF > 3) and p_real < 0.01. B is uninformative when the median injected ln BF < 1.

"wing" uses the moon's dips outside the planet's transit, where the planet-only model is flat. "phot" adds the
phase-dependent variation inside the planet's transit when B has its own planet fit. "timing" compares B's measured
transit times to the barycentric wobble the moon's mass causes at each phase. "full" combines wing photometry and timing,
sharing the phase of each transit. The self-test (A's moon on A's own data) shows how much of A's evidence these
statistics recover.

    python -m exomoons.multi_replicate
Output: results_multi/replication.csv
"""
import json
import warnings

import numpy as np
import pandas as pd

from . import multi, search, transit as tr
from .physics import G

PROD = multi.OUT / "products"
LC_INSTR = ("kepler", "k2", "tess", "corot")
VISIT_INSTR = ("cheops", "jwst")
N_PHASE = 24
N_INJ = 400
VARIANTS = ("full", "phot", "wing", "timing")


def load_summary(pid, instr):
    f = PROD / search.safe_name(pid) / instr / "summary.json"
    return json.loads(f.read_text()) if f.exists() else None


def signals(min_dlnz=3.0):
    """Pandora signals (ln B > min_dlnz) on sample planets with room, with their best-fit moon."""
    out = []
    for f in PROD.glob("*/*/summary.json"):
        if f.parent.name not in LC_INSTR:
            continue
        d = json.loads(f.read_text())
        db = d.get("det_best")
        if d.get("dlnz") is None or not np.isfinite(d["dlnz"]) or d["dlnz"] <= min_dlnz or not db:
            continue
        out.append(dict(pid=d["pid"], instr=d["instr"], dlnz=d["dlnz"], det_candidate=d.get("det_candidate"),
                        moon=db["moon"]))
    return out


def _calibrated(instr):
    f = multi.OUT / "timing_calibration.json"
    if f.exists():
        return json.loads(f.read_text()).get(instr, {}).get("scale", 1.0)
    return 1.0


def joint_ephemeris(pid):
    """(T0, P) of the joint linear ephemeris (multi_joint timing), if the planet has one."""
    f = multi.OUT / "timing.csv"
    if not f.exists():
        return None
    tt = _TIMING.setdefault("t", pd.read_csv(f).set_index("pid"))
    if pid in tt.index and np.isfinite(tt.loc[pid, "P"]):
        return float(tt.loc[pid, "T0"]), float(tt.loc[pid, "P"])
    return None


_TIMING = {}


def window_data(pid, instr, half_fn):
    """B's transits: dicts with the barycentre time tc, the window points (t, f, e, cadence [s]) and, where B
    timed that transit, its O-C and calibrated error [d] about B's linear ephemeris."""
    s = load_summary(pid, instr)
    if s is None or s.get("status") not in ("ok",):
        return None, None
    tf = PROD / search.safe_name(pid) / instr / "transits.csv"
    tv = pd.read_csv(tf) if tf.exists() else pd.DataFrame()
    scale = _calibrated(instr)
    if instr in LC_INSTR:
        f = PROD / search.safe_name(pid) / instr / "window.npz"
        if not f.exists():
            return None, None
        w = np.load(f)
        g = {k[2:]: s[k] for k in s if k.startswith("g_")}
        if s.get("T0_lin") is not None and np.isfinite(s.get("T0_lin", np.nan)):
            g["T0"], g["P"] = s["T0_lin"], s["P_lin"]   # B's own linear ephemeris of its good transit times
        t, fl, e, cad = w["t"], w["f"], w["e"], w["cad"]
        half = half_fn(g)
        good = tv[tv.good.fillna(False).astype(bool)] if len(tv) else tv
        out = []
        for n in np.unique(np.round((t - g["T0"]) / g["P"]).astype(int)):
            tc = g["T0"] + n * g["P"]
            m = np.abs(t - tc) < half
            if (np.abs(t[m] - tc) < 0.5 * g["T14"]).sum() < 3:
                continue
            d = dict(tc=tc, t=t[m], f=fl[m], e=e[m], cad=cad[m], oc=np.nan, oc_err=np.nan)
            if len(good):
                j = np.argmin(np.abs(good.Tc.values - tc))
                if abs(good.Tc.values[j] - tc) < 0.5 * g["T14"]:
                    d["oc"], d["oc_err"] = good.Tc.values[j] - tc, good.Tc_err.values[j] * scale
                    d["tc_meas"] = good.Tc.values[j]
            out.append(d)
        # timing about the joint ephemeris of all instruments: B's own line through two or three transits would
        # absorb any wobble (with two transits it passes through both)
        J = joint_ephemeris(pid)
        for d in out:
            if "tc_meas" in d:
                if J is not None:
                    d["oc"] = d["tc_meas"] - (J[0] + np.round((d["tc_meas"] - J[0]) / J[1]) * J[1])
                elif len(good) < 4:
                    d["oc"] = np.nan
        return g, out
    # CHEOPS / JWST visits: the transit shape of the reference instrument, the joint linear ephemeris
    vf = PROD / search.safe_name(pid) / instr / "visits.npz"
    if not len(tv) or not vf.exists():
        return None, None
    tv = tv[(tv.status == "ok") & tv.good.fillna(False).astype(bool)]
    if tv.empty:
        return None, None
    ref = None
    for ri in LC_INSTR:
        r = load_summary(pid, ri)
        if r and r.get("status") == "ok" and (ref is None or r["g_snr"] > ref["g_snr"]):
            ref = r
    if ref is None:
        return None, None
    g = {k[2:]: ref[k] for k in ref if k.startswith("g_")}
    tim = multi.OUT / "timing.csv"
    if tim.exists():
        tt = pd.read_csv(tim).set_index("pid")
        if pid in tt.index and np.isfinite(tt.loc[pid, "P"]):
            g["T0"], g["P"] = float(tt.loc[pid, "T0"]), float(tt.loc[pid, "P"])
    # the visits' depth relative to the reference: same planet, other band / aperture; and their own duration (the
    # visit template's T14 stretched by the fits: the reference instrument's can be short, see multi_joint.visit_stack)
    g["k"] = g["k"] * np.sqrt(max(np.median(tv.delta) / max(g["depth"], 1e-9), 1e-4))
    vs = json.loads((PROD / search.safe_name(pid) / instr / "summary.json").read_text())
    g["T14"] = max(g["T14"], 1.05 * vs.get("g_T14", g["T14"]) * float(np.median(tv.s)))
    d = np.load(vf)
    half = half_fn(g)
    out = []
    for k in sorted({k.split("_")[1] for k in d.files}, key=int):
        t, fl, e = d[f"t_{k}"], d[f"flat_{k}"], d[f"e_{k}"]
        j = np.argmin(np.abs(tv.Tc.values - np.median(t)))
        if abs(tv.Tc.values[j] - np.median(t)) > 1.0:
            continue
        n = np.round((tv.Tc.values[j] - g["T0"]) / g["P"])
        tc = g["T0"] + n * g["P"]
        m = np.abs(t - tc) < half
        if m.sum() < 20:
            continue
        out.append(dict(tc=tc, t=t[m], f=fl[m], e=e[m] * tv.beta.values[j],
                        cad=np.full(m.sum(), tv.cadence_s.values[j]), oc=tv.Tc.values[j] - tc,
                        oc_err=tv.Tc_err.values[j] * scale))
    return g, out


def transit_models(g, moon, k_ratio, tr_, in_transit=True):
    """At every moon phase, on B's window points: the moon's photometric signal v (its own dip outside the planet's
    transit; inside it, the dip minus its phase average, since a planet-only fit absorbs the average), and the shift
    of the planet's transit (barycentric wobble) from the centroid of its Pandora transit. Also the mask of points
    outside the transit. in_transit=False: no in-transit part (visits, whose planet model is not B's own fit)."""
    import pandoramoon as pandora
    t, cad = tr_["t"], tr_["cad"]
    wing = np.abs(t - tr_["tc"]) > 0.5 * g["T14"] + 2 * np.max(cad) / 86400
    use = np.ones(len(t), bool) if in_transit else wing
    tw, cw = t[use], cad[use]
    from .transit import exposure_factor
    ss = exposure_factor(cad)
    off = (np.arange(ss) + 0.5 - ss / 2) / ss
    ts_w = (tw[:, None] + off[None, :] * (cw[:, None] / 86400)).ravel()
    fine = tr_["tc"] + np.linspace(-0.75, 0.75, 601) * g["T14"]
    ts = np.ascontiguousarray(np.concatenate([ts_w, fine]))
    r_m = moon["r_moon"] * k_ratio
    common = (g["u1"], g["u2"], moon["R_star"], g["P"], g["aR"], g["k"], g["b"], 0.0, 0.0, tr_["tc"], 0.0,
              moon["M_planet"])

    def run(tau, M):
        fp, fm, _ = pandora.pandora_flux(*common, r_m, moon["per_moon"], tau, moon["Omega_moon"], moon["i_moon"],
                                         0.0, 0.0, M, g["P"], 1, 0.0, 1.0, ts)
        fp, fm = np.asarray(fp), np.asarray(fm)
        nw = len(ts_w)
        dip = fm[:nw].reshape(-1, ss).mean(axis=1) - 1 if nw else np.zeros(0)
        dp = 1 - fp[nw:]
        cen = np.sum(fine * dp) / np.sum(dp) if dp.sum() > 0 else tr_["tc"]
        return dip, cen

    _, cen0 = run(0.0, 1e-12 * moon["M_planet"])
    dips, shifts = [], []
    for tau in (np.arange(N_PHASE) + 0.5) / N_PHASE:
        dip, cen = run(tau, moon["M_moon"])
        dips.append(dip)
        shifts.append(cen - cen0)
    V = np.array(dips)
    wu = wing[use]
    V[:, ~wu] -= V[:, ~wu].mean(axis=0)   # in transit: only the variation about the phase average
    return use, wu, V, np.array(shifts)


def planet_model(g, tr_):
    """B's planet-only model at the window points (its own global fit, at its linear ephemeris)."""
    m = tr.Model(tr_["t"], tr_["cad"])
    return m(tr_["tc"], g["P"], g["k"], g["aR"], g["b"], g["u1"], g["u2"])


def logmeanexp(x, axis=-1):
    m = np.max(x, axis=axis, keepdims=True)
    return (m + np.log(np.mean(np.exp(x - m), axis=axis, keepdims=True))).squeeze(axis)


def _phase_scores(residual, templates, phases, rng):
    """Per-phase log likelihood ratios for whitened inputs, with the observed scores in row zero."""
    observed = templates @ residual
    penalty = 0.5 * np.sum(templates**2, axis=1)
    if phases is None:
        return (observed - penalty)[None, :]
    # In templates.T = Q @ R, independent standard normal noise stays standard normal in the columns of Q.
    # Draw those components directly so long light curves need no array of shape (draws, cadences).
    factor = np.linalg.qr(templates.T, mode="r")
    noise = rng.standard_normal((len(phases), factor.shape[0]))
    simulated = (factor[:, phases].T + noise) @ factor
    return np.vstack((observed, simulated)) - penalty


def predictive(g, moon, k_ratio, transits, rng, visits=False):
    """ln BF of A's moon on B's transits (phase marginalised per transit): its dips outside the planet's transit
    ("wing"), plus its transit-to-transit changes inside the transit ("phot"), its pull on the planet alone
    ("timing"), and wing only + timing sharing the phase ("full"). Pass rng=None to score only the observations."""
    if not transits:
        return None
    n_ref = N_INJ if rng is not None else 0
    phases = rng.integers(N_PHASE, size=(len(transits), n_ref)) if rng is not None else [None] * len(transits)
    scores = {v: np.zeros(1 + n_ref) for v in VARIANTS}
    zero = np.zeros((1 + n_ref, N_PHASE))
    n_dip = n_tim = 0
    for tr_, injected_phase in zip(transits, phases):
        use, wu, V, dt = transit_models(g, moon, k_ratio, tr_, in_transit=not visits)
        wing = phot = timing = zero
        if use.any():
            n_dip += 1
            sigma = tr_["e"][use]
            model = 1.0 if visits else planet_model(g, tr_)[use]
            r = (tr_["f"][use] - model) / sigma
            templates = V / sigma
            if wu.any():
                wing = _phase_scores(r[wu], templates[:, wu], injected_phase, rng)
            phot = wing
            if (~wu).any():
                phot = wing + _phase_scores(r[~wu], templates[:, ~wu], injected_phase, rng)
        if np.isfinite(tr_["oc"]) and tr_["oc_err"] > 0:
            n_tim += 1
            sigma = tr_["oc_err"]
            timing = _phase_scores(np.array([tr_["oc"] / sigma]), dt[:, None] / sigma, injected_phase, rng)
        for v, phase_scores in dict(wing=wing, phot=phot, timing=timing, full=wing + timing).items():
            scores[v] += logmeanexp(phase_scores)
    out = {}
    for v, values in scores.items():
        observed, reference = values[0], values[1:]
        r = dict(lnbf_obs=float(observed), n_transits=len(transits), n_phot=n_dip, n_timed=n_tim)
        if n_ref:
            q05, median, q95 = np.quantile(reference, (0.05, 0.5, 0.95))
            r.update(lnbf_inj_med=float(median), lnbf_inj_q05=float(q05), lnbf_inj_q95=float(q95),
                     p_real=float((1 + np.count_nonzero(reference <= observed)) / (1 + n_ref)))
        out[v] = r
    return out


def half_window(moon):
    """Fit window half-width for a moon: its largest separation from the planet in time plus a transit."""
    a = (G * (moon["M_planet"] + moon["M_moon"]) * (moon["per_moon"] * 86400) ** 2 / (4 * np.pi**2)) ** (1 / 3)

    def f(g):
        v = 2 * np.pi * g["aR"] * moon["R_star"] / (g["P"] * 86400)
        return max(1.2 * a / v / 86400 + g["T14"], 1.5 * g["T14"])  # a / v in seconds -> days
    return f


N_NULL = 24
DENSITY_MAX = 20.0  # g/cm3: a denser moon is not physical (Kipping et al. 2022 capped their fits there)


def null_moons(moon, pool, rng, n=N_NULL):
    """Moons Pandora fitted to OTHER planets, put on this planet in units of its own scale (moon radius over planet
    radius, moon period over planet period, mass ratio, orbit orientation). B's data favouring these as much as A's
    moon means B's support is B's own noise or B's timing, not this moon."""
    out = []
    for j in rng.choice(len(pool), size=min(n, len(pool)), replace=False):
        q = pool[j]
        m = dict(moon)
        m["r_moon"] = q["r_moon"] / q["r_planet"] * moon["r_planet"]
        m["per_moon"] = q["per_moon"] / q["per_bary"] * moon["per_bary"]
        m["M_moon"] = q["M_moon"] / q["M_planet"] * moon["M_planet"]
        m["Omega_moon"], m["i_moon"] = q["Omega_moon"], q["i_moon"]
        out.append(m)
    return out


def density(moon):
    r = moon["r_moon"] * moon["R_star"]
    return moon["M_moon"] / (4 / 3 * np.pi * r**3) / 1000 if r > 0 else np.inf


def verdict(r, dens=np.nan):
    """refuted: B would see the moon (median injected ln BF > 3) and does not (p_real < 0.01). uninformative: B would
    not see it (median injected ln BF < 1). supported: ln BF > 3 AND above 95 % of the swapped moons on the same
    data (p_null < 0.05), with a finite ln BF > 3 after dropping B's strongest transit. 'supported_unphysical' when
    the moon is denser than DENSITY_MAX (its support is then timing or shape that a moon cannot explain).
    consistent: the rest."""
    if r is None:
        return "no_data"
    if r["lnbf_inj_med"] < 1:
        return "uninformative"
    if r["lnbf_inj_med"] > 3 and r["p_real"] < 0.01:
        return "refuted"
    drop_top = r.get("lnbf_obs_drop_top", np.nan)
    if r["lnbf_obs"] > 3 and r.get("p_null", 1.0) < 0.05 and np.isfinite(drop_top) and drop_top > 3:
        return "supported" if dens <= DENSITY_MAX else "supported_unphysical"
    return "consistent"


def run(seed=11):
    rng = np.random.default_rng(seed)
    sig = signals()
    print(f"{len(sig)} single-instrument Pandora signals (ln B > 3)", flush=True)
    rows = []
    for s in sig:
        pid, A, moon = s["pid"], s["instr"], s["moon"]
        sa = load_summary(pid, A)
        kA = sa["g_k"]
        hf = half_window(moon)
        pool_others = [q["moon"] for q in sig if q["pid"] != pid and q["moon"]["r_planet"] > 0]
        for B in LC_INSTR + VISIT_INSTR:
            gB, trB = window_data(pid, B, hf)
            base = dict(pid=pid, A=A, dlnz_A=s["dlnz"], cand_A=s["det_candidate"], B=B,
                        r_moon_re=moon["r_moon"] * moon["R_star"] / 6.3781e6,
                        M_moon_me=moon["M_moon"] / 5.9722e24, per_moon_d=moon["per_moon"],
                        dens_gcc=(moon["M_moon"] / (4 / 3 * np.pi * (moon["r_moon"] * moon["R_star"]) ** 3) / 1000)
                        if moon["r_moon"] > 0 else np.nan)
            if gB is None or not trB:
                continue
            try:
                res = predictive(gB, moon, gB["k"] / kA, trB, rng, visits=B in VISIT_INSTR)
                nulls = [predictive(gB, m, gB["k"] / kA, trB, None, visits=B in VISIT_INSTR)
                         for m in null_moons(moon, pool_others, rng)]
            except Exception as e:  # noqa: BLE001
                rows.append(base | dict(status=f"error: {type(e).__name__}: {e}"))
                continue
            # a moon that beats every swapped moon is tested against the whole pool (24 swaps cannot give p < 0.04;
            # K2-136 c's TESS support beat all 24 but only 7.6 % of 223), and support must survive dropping B's
            # strongest transit (62 of its 68 came from one TESS transit)
            if res and any(res[v]["lnbf_obs"] > 3 and all(x is None or x[v]["lnbf_obs"] < res[v]["lnbf_obs"]
                                                          for x in nulls) for v in VARIANTS):
                nulls = [predictive(gB, m, gB["k"] / kA, trB, None, visits=B in VISIT_INSTR)
                         for m in null_moons(moon, pool_others, rng, n=len(pool_others))]
            jk = {}
            if res and len(trB) >= 2:
                per = [predictive(gB, moon, gB["k"] / kA, [x], None, visits=B in VISIT_INSTR) for x in trB]
                for v in VARIANTS:
                    c = np.array([q[v]["lnbf_obs"] for q in per])
                    jk[v] = float(res[v]["lnbf_obs"] - c.max())
            for var in VARIANTS:
                r = res[var] if res else None
                if r is not None:
                    r = r | dict(lnbf_obs_drop_top=jk.get(var, np.nan))
                    nv = np.array([x[var]["lnbf_obs"] for x in nulls if x is not None])
                    r = r | dict(lnbf_null_med=float(np.median(nv)) if len(nv) else np.nan,
                                 lnbf_null_q95=float(np.quantile(nv, 0.95)) if len(nv) else np.nan,
                                 p_null=float((1 + np.sum(nv >= r["lnbf_obs"])) / (1 + len(nv))))
                rows.append(base | dict(variant=var, self=B == A, status="ok" if r else "no_transits",
                                        verdict=verdict(r, base["dens_gcc"]), **(r or {})))
        print(f"{pid} ({A}, ln B {s['dlnz']:.1f}) done", flush=True)
    df = pd.DataFrame(rows)
    df.to_csv(multi.OUT / "replication.csv", index=False)
    return df


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run()
