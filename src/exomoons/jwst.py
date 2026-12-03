"""JWST-only exomoon search (EXOMOONS_RUN=jwst, results_jwst/): the TESS / Kepler search and screening applied to the
JWST transit observations alone.

    python -m exomoons.jwst catalog            planets and visits -> results_jwst/planets.csv, jwst_visits.csv
    python -m exomoons.jwst download [THREADS]  white-light curves -> data/multi/jwst/, data/manifest_jwst_run.csv
    python -m exomoons.search WORKERS            the search (EXOMOONS_RUN=jwst)

Sample: every planet (NASA Exoplanet Archive confirmed transiting planets and TOIs, merged by the multi-instrument
census, results_multi/coverage.csv) of a star with at least one public JWST time-series observation (MAST: 650 of
716 calibrated TSOs, 2022-04 to 2026-11) holding at least half of a predicted primary transit. The star's other
planets are kept so that their transits can be masked. Ephemerides: the catalog's most precise at the JWST visits.
Only the JWST photometry is searched; catalog periods are needed to count cycles between visits years apart, and are
the period of planets with a single JWST transit.

Data: the STScI pipeline's stage-3 white-light curves (_whtlt.ecsv; BJD_TDB). NIRSpec's two detectors (NRS1, NRS2:
one spectrum split in wavelength) are summed when both are there; NIRISS SOSS: order 1 (the others are faint or
partly missing). read_whtlt drops the first 20 min of every exposure segment (detector settling), clips single 5-sigma
outliers against a running median, bins to 60 s (the native integrations are 0.6-116 s) and takes the error from the
point-to-point scatter (the files carry none). In the pipeline's light-curve table, 'tic' is the TIC id, 'sector' is
the visit's place among all the run's visits in time order (so a visit is a "sector": its own noise level, baseline
and, in the free-depth rerun, its own depth) and 'product' the instrument mode (JWST-<instrument>-<disperser>).

What changes against the TESS / Kepler runs (everything else is the same code):
  - Detrending: a JWST visit lasts 1.5-60 h (median 6 h), shorter than the biweight windows of the first pass and of
    Pandora's prepare_lightcurve (0.5 d, 4 T14). The visit's systematics are instead fitted per exposure segment as a
    line in time (offset and slope; the usual white-light baseline), on the points outside the masked transit, and
    divided out (prepare_lightcurve here, installed in place of Pandora's for this run; the screening reruns vary it:
    quadratic, an exponential ramp, a biweight within the visit, a wider transit mask). A segment whose transit leaves
    out-of-transit data on one side only gets an offset (a slope would be an extrapolation across the transit).
    Noise: the point-to-point scatter per visit, times the visit's red-noise factor beta from its out-of-transit
    residuals on bins of T14 / 4 (at least 4 cadences; the value pooled over all visits where a visit has fewer than 6
    bins, with shorter bins down to 15 min where the pool has 10 or fewer); JWST visits have no signal-free stretch
    beyond the moon's reach, from which Pandora takes them.
  - One transit shape across instrument modes (mode_correct, in place of the TESS products' depth correction): the
    white-light depth and limb darkening differ between modes (bandpass, the planet's atmosphere), which a moon could
    fit. For a planet seen in two or more modes, each mode's radius ratio and limb darkening are fitted with the
    orbit held at the global fit, and the difference between that mode's model and the global one is subtracted
    within the transit; a moon's own dips are additive and stay.
  - Per-transit fits take a baseline of max(T14, 1 h) each side (TESS: max(T14, 0.2 d), longer than most visits).
  - Single-visit planets are searched (min_transits=1); their signals cannot pass Pandora's epoch jackknife nor be
    refitted without their strongest transit, and go to the "cannot be tested" tier.
"""
import json
import re
import sys

import numpy as np
import pandas as pd

from .config import BTJD0, DATA, ROOT, RESULTS

MDATA = DATA / "multi"
VISITS = RESULTS / "jwst_visits.csv"
MANIFEST_RUN = DATA / "manifest_jwst_run.csv"
SETTLE_D = 20 / 1440       # dropped at the start of every exposure segment (detector settling)
SEG_GAP_D = 30 / 1440      # a gap longer than this starts a new exposure segment (its own baseline)
VISIT_GAP_D = 0.25         # ... and longer than this a new visit
BIN_S = 60.0               # binned cadence
MIN_SIDE_PTS = 10          # out-of-transit points needed on each side of the masked transit for a slope
MIN_BASELINE_D = 1 / 24    # per-transit fits: baseline of max(T14, this) on each side


# ------------------------------------------------------------------------------------------------ catalog

def mode_of(obs_id):
    """Instrument mode from a MAST obs_id, e.g. 'jw01118-o005_t013_nirspec_f290lp-g395h-s1600a1-sub2048' -> NIRSPEC-G395H"""
    parts = obs_id.split("_")
    inst = parts[2].upper()
    opt = parts[3].lower().split("-") if len(parts) > 3 else []
    if inst == "NIRSPEC":
        g = next((x for x in opt if re.fullmatch(r"(prism|g\d{3}[hm])", x)), "?")
        return f"NIRSPEC-{g.upper()}"
    if inst == "NIRISS":
        return "NIRISS-SOSS" if "gr700xd" in opt else "NIRISS-" + "-".join(opt[:2]).upper()
    if inst == "NIRCAM":
        f = next((x for x in opt if re.fullmatch(r"f\d{3}[wmn]2?", x)), "?")
        return f"NIRCAM-{f.upper()}"
    if inst == "MIRI":
        return "MIRI-LRS" if "p750l" in opt else "MIRI-" + "-".join(opt[:1]).upper()
    return inst


def catalog():
    """Planets of every star with a public JWST visit holding >= half a predicted transit (results_multi's census),
    with the catalog ephemeris most precise at that star's JWST visits; and the visits (jwst_visits.csv)."""
    from . import multi
    from .catalog import fill_physical
    RESULTS.mkdir(parents=True, exist_ok=True)
    cov = pd.read_csv(ROOT / "results_multi" / "coverage.csv")
    obs = multi.load_jwst_obs()
    obs = obs[obs.dataRights == "PUBLIC"].set_index("obs_id")
    hit = cov[cov.n_jwst > 0]
    hosts = sorted(set(hit.tic.astype(int)))
    pl = cov[cov.tic.isin(hosts)].copy()
    # epochs of each star's JWST visits: the ephemeris is chosen for them
    t_star = {}
    for r in hit.itertuples():
        ts = [0.5 * (obs.loc[o, "t_start"] + obs.loc[o, "t_end"]) for o in r.jwst_obs.split(";") if o in obs.index]
        t_star.setdefault(int(r.tic), []).extend(ts)
    rows, sig_max = [], {}
    for _, r in pl.iterrows():
        ts = np.array(t_star[int(r.tic)])
        tj = float(np.median(ts))
        cands = [tuple(float(v) for v in x) for x in json.loads(r.ephs)] if isinstance(r.ephs, str) else None
        eph = multi.best_ephemeris(r, t_ref=tj, cands=cands)
        if eph is None:
            continue
        P, T0, Pe, Te = eph
        Pe = Pe if np.isfinite(Pe) and Pe > 0 else 1e-4 * P
        Te = Te if np.isfinite(Te) and Te > 0 else 0.01
        eph = (P, T0, Pe, Te)
        d = r.to_dict()
        n = np.round((tj - T0) / P)
        d.update(period=P, t0=T0 + n * P, period_err=Pe, t0_err=float(multi.predicted_sigma(eph, T0 + n * P)),
                 tic=int(r.tic), source="multi census", controversial=0, toi_sectors="",
                 jwst_t_ref=tj, n_jwst=int(r.n_jwst))
        # the largest predicted transit-time error at the star's visits (the search's ephemeris window)
        sig_max[d["pid"]] = 24 * float(max(multi.predicted_sigma(eph, x) for x in ts))
        rows.append(d)
    p = pd.DataFrame(rows)
    keep = ["pid", "tic", "toi", "pl_name", "disp", "period", "period_err", "t0", "t0_err", "dur_hr", "depth_ppm",
            "rp_re", "mp_me", "rs", "ms", "teff", "logg", "tmag", "ra", "dec", "toi_sectors", "mp_source", "source",
            "controversial", "n_jwst", "jwst_obs", "moon_room", "jwst_t_ref"]
    p = fill_physical(p[keep])  # ecl_lat, n_planets_star, masses from radii where missing
    p["sigma_t_pred_hr"] = p.pid.map(sig_max)
    p = p.sort_values(["tic", "period"]).reset_index(drop=True)
    p.to_csv(RESULTS / "planets.csv", index=False)
    # visits: every public JWST TSO within MATCH_ARCSEC of a host that holds >= half a transit of one of its planets
    vis = sorted({o for x in hit.jwst_obs.dropna() for o in x.split(";") if o in obs.index})
    v = obs.loc[vis].reset_index()
    tic_of = {o: int(r.tic) for r in hit.itertuples() for o in r.jwst_obs.split(";")}
    v["tic"] = v.obs_id.map(tic_of)
    v["mode"] = v.obs_id.map(mode_of)
    v["planets"] = v.obs_id.map(lambda o: ";".join(hit.pid[hit.jwst_obs.fillna("").str.contains(o, regex=False)]))
    v = v.sort_values("t_start").reset_index(drop=True)
    v["sector"] = np.arange(1, len(v) + 1)
    v[["obs_id", "obsid", "tic", "target_name", "instrument_name", "filters", "mode", "proposal_id", "t_start",
       "t_end", "t_exptime", "sector", "planets"]].to_csv(VISITS, index=False)
    print(f"{len(hosts)} stars, {len(p)} planets ({int((p.n_jwst > 0).sum())} with JWST transits), {len(v)} visits")
    print(v["mode"].value_counts().to_string())
    return p, v


def download(threads=4):
    """The visits' white-light curves (shared with the multi-instrument study's data/multi/jwst/) and the run's
    manifest: tic, sector (visit number), product (JWST-<mode>[-NRS1]), path, obs_id, status."""
    import concurrent.futures as cf
    from astroquery.mast import Observations
    from . import multi
    v = pd.read_csv(VISITS)
    ses = multi._session()

    def one(r):
        try:
            prods = Observations.get_product_list(str(int(r.obsid))).to_pandas()
        except Exception as e:  # noqa: BLE001
            return dict(obs_id=r.obs_id, status=f"error:list:{type(e).__name__}")
        w = prods[(prods.productSubGroupDescription == "WHTLT") & (prods.dataRights == "PUBLIC")]
        if w.empty:
            return dict(obs_id=r.obs_id, status="no_whtlt")
        x = w.iloc[0]
        url = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=" + x.dataURI
        path = MDATA / "jwst" / x.productFilename
        st, nb = multi._get_file(ses, url, path, min_bytes=100)
        return dict(obs_id=r.obs_id, file=x.productFilename, path=str(path.relative_to(DATA)), status=st, bytes=nb,
                    n_whtlt=len(w))

    have = {}
    old = MDATA / "manifest_jwst.csv"
    if old.exists():
        o = pd.read_csv(old)
        have = {r.obs_id: dict(obs_id=r.obs_id, file=r.file, path=r.path, status=r.status, bytes=r.bytes)
                for r in o.itertuples() if r.status == "ok" and (DATA / r.path).exists()}
    todo = [r for r in v.itertuples() if r.obs_id not in have]
    print(f"{len(v)} visits, {len(have)} already on disk, fetching {len(todo)}", flush=True)
    rows = list(have.values())
    with cf.ThreadPoolExecutor(threads) as ex:
        rows += list(ex.map(one, todo))
    man = pd.DataFrame(rows).merge(v[["obs_id", "tic", "sector", "mode", "t_start", "t_end"]], on="obs_id", how="right")
    man["status"] = man.status.fillna("missing")
    # the white light actually used (whtlt_columns): NIRSpec high-resolution gratings name their detectors (G395H:
    # NRS1 2.9-3.7 um, NRS2 3.8-5.2 um); files without a sound white light are listed with status "bad_whitelight"
    from astropy.table import Table
    prod = []
    for i, r in enumerate(man.itertuples()):
        p = f"JWST-{r.mode}"
        if r.status == "ok":
            _, fcols, det = whtlt_columns(Table.read(DATA / r.path, format="ascii.ecsv"))
            if not fcols:
                man.loc[man.index[i], "status"] = "bad_whitelight"
            elif det and re.fullmatch(r"NIRSPEC-G\d{3}[HM]", str(r.mode)):
                p += f"-{det}"
        prod.append(p)
    man["product"] = prod
    man.to_csv(MANIFEST_RUN, index=False)
    print(man.status.value_counts().to_string())
    print(man["product"].value_counts().to_string())
    return man


# ------------------------------------------------------------------------------------------------ light curves

def _p2p(f):
    d = np.diff(f[np.isfinite(f)])
    return 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2) if len(d) > 10 else np.nan


def segments(t, gap=SEG_GAP_D):
    seg = np.zeros(len(t), int)
    if len(t) > 1:
        seg[1:] = np.cumsum(np.diff(t) > gap)
    return seg


def column_ok(x):
    """A white-light column the STScI pipeline extracted soundly: positive median, < 1 % negative or NaN values and a
    point-to-point scatter below 2 %. Most NIRSpec G395H files have a broken NRS1 white light (negative median, scatter
    of several 100 %; 101 of 103) next to a sound NRS2 one, and every G395M file (NRS1 only) is broken."""
    x = np.asarray(x, float)
    f = x[np.isfinite(x)]
    if len(f) < 50 or np.mean(np.isfinite(x)) < 0.5:
        return False
    med = np.median(f)
    if not med > 0 or np.mean(f < 0) > 0.01:
        return False
    d = np.diff(f)
    return bool(1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2) / med < 0.02)


def whtlt_columns(tab):
    """(time column, flux columns to sum, detector label) of a _whtlt table: NIRSpec's NRS1 / NRS2 white lights that
    pass column_ok (summed when both do and share time stamps), NIRISS SOSS order 1, else whitelight_flux."""
    cols = tab.colnames
    if "whitelight_flux_NRS1" in cols:
        good = [d for d in ("NRS1", "NRS2") if f"whitelight_flux_{d}" in cols and column_ok(tab[f"whitelight_flux_{d}"])]
        if len(good) == 2:
            t1, t2 = np.asarray(tab["BJD_TDB_NRS1"], float), np.asarray(tab["BJD_TDB_NRS2"], float)
            if not (len(t1) == len(t2) and np.nanmax(np.abs(t1 - t2)) < 1e-5):
                good = ["NRS2"] if np.nanstd(np.diff(np.asarray(tab["whitelight_flux_NRS2"], float))) < \
                    np.nanstd(np.diff(np.asarray(tab["whitelight_flux_NRS1"], float))) else ["NRS1"]
        if not good:
            return None, [], ""
        return f"BJD_TDB_{good[0]}", [f"whitelight_flux_{d}" for d in good], "".join(good).replace("NRS1NRS2", "NRS12")
    if "whitelight_flux_order_1" in cols:
        return ("BJD_TDB", ["whitelight_flux_order_1"], "") if column_ok(tab["whitelight_flux_order_1"]) else (None, [], "")
    return ("BJD_TDB", ["whitelight_flux"], "") if column_ok(tab["whitelight_flux"]) else (None, [], "")


def read_whtlt(path, sector, product=""):
    """One visit's white-light curve in lc._read_one's format (see the module docstring)."""
    from astropy.table import Table
    from scipy.ndimage import median_filter
    tab = Table.read(path, format="ascii.ecsv")
    tcol, fcols, _ = whtlt_columns(tab)
    if tcol is None:
        return None
    t = np.asarray(tab[tcol], float)
    f = np.sum([np.asarray(tab[c], float) for c in fcols], axis=0)
    t = t + 2400000.5 - BTJD0
    ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
    t, f = t[ok], f[ok]
    o = np.argsort(t)
    t, f = t[o], f[o]
    keep = np.concatenate([[True], np.diff(t) > 0]) if len(t) else np.zeros(0, bool)
    t, f = t[keep], f[keep]
    if len(t) < 50:
        return None
    seg = segments(t)
    keep = np.ones(len(t), bool)
    for s in np.unique(seg):
        m = seg == s
        keep &= ~(m & (t < t[m].min() + SETTLE_D))
    t, f, seg = t[keep], f[keep], seg[keep]
    if len(t) < 50:
        return None
    for s in np.unique(seg):
        f[seg == s] /= np.median(f[seg == s])
    # single outliers (cosmic rays the pipeline missed) against a running median of 9 integrations
    r = f - median_filter(f, 9, mode="nearest")
    sig = _p2p(f)
    k = np.abs(r) < 5 * sig if np.isfinite(sig) and sig > 0 else np.ones(len(f), bool)
    t, f, seg = t[k], f[k], seg[k]
    # bin to BIN_S within each segment (bins with fewer than half the expected integrations dropped)
    cad0 = float(np.median(np.diff(t))) * 86400
    if cad0 < 0.75 * BIN_S:
        tb, fb, sb = [], [], []
        for s in np.unique(seg):
            m = seg == s
            ts, fs = t[m], f[m]
            idx = np.floor((ts - ts[0]) * 86400 / BIN_S).astype(int)
            cnt = np.bincount(idx)
            need = 0.5 * BIN_S / cad0
            good = np.flatnonzero(cnt >= max(need, 1))
            if not len(good):
                continue
            tb.append((np.bincount(idx, ts) / np.maximum(cnt, 1))[good])
            fb.append((np.bincount(idx, fs) / np.maximum(cnt, 1))[good])
            sb.append(np.full(len(good), s))
        if not tb:
            return None
        t, f, seg = np.concatenate(tb), np.concatenate(fb), np.concatenate(sb)
        cad = BIN_S
    else:
        cad = float(round(cad0))
    if len(t) < 30:
        return None
    e = np.empty(len(t))
    for s in np.unique(seg):
        m = seg == s
        e[m] = _p2p(f[m]) if m.sum() > 20 else _p2p(f)
    if not np.all(np.isfinite(e) & (e > 0)):
        return None
    n = len(t)
    nan = np.full(n, np.nan)
    return dict(time=t, flux=f, err=e, sector=np.full(n, sector), sap=nan.copy(), cadence_s=np.full(n, cad),
                centr1=nan.copy(), centr2=nan.copy(), bkg=nan.copy(), dumps=np.zeros(0), crowdsap=np.nan)


# ------------------------------------------------------------------------------------------------ detrending

def visit_ids(t, gap=VISIT_GAP_D):
    return segments(t, gap)


def baseline_trend(t, f, inmask, model="linear", window_d=None):
    """Systematics trend of every exposure segment, fitted on the points outside inmask (the transits):
    linear (offset + slope), quadratic, ramp (linear + exponential ramp from the segment's start, time scale 15 min),
    or biweight (wotan, window_d wide; Pandora's default method, within the segment). A segment with out-of-transit
    data on one side of its masked part only gets an offset (polynomials) instead of an extrapolated slope; a
    segment with fewer than 10 out-of-transit points gets no trend (NaN: dropped, as Pandora drops the points where
    wotan has no trend). Returns the trend (NaN where none) and the polynomial order used per segment."""
    trend = np.full(len(t), np.nan)
    seg = segments(t)
    orders = {}
    for s in np.unique(seg):
        m = np.flatnonzero(seg == s)
        ts, fs, ms = t[m], f[m], inmask[m]
        out = ~ms & np.isfinite(fs)
        if out.sum() < 10:
            continue
        if model == "biweight":
            from wotan import flatten
            _, tr_ = flatten(ts, fs, method="biweight", window_length=window_d, return_trend=True, mask=ms,
                             break_tolerance=0.5)
            ok = np.isfinite(tr_)
            if ok.sum() < 10:
                continue
            trend[m] = np.where(ok, tr_, np.nan)
            orders[int(s)] = "biweight"
            continue
        order = {"linear": 1, "quadratic": 2, "ramp": 1}[model]
        if ms.any():
            lo, hi = ts[ms].min(), ts[ms].max()
            n_before, n_after = int((out & (ts < lo)).sum()), int((out & (ts > hi)).sum())
            if n_before < MIN_SIDE_PTS or n_after < MIN_SIDE_PTS:
                order = 0
        span = max(float(np.ptp(ts)), 1e-3)
        x = (ts - ts.mean()) / span
        cols = [x ** k for k in range(order + 1)]
        if model == "ramp" and order > 0:
            cols.append(np.exp(-(ts - ts.min()) / (15 / 1440)))
        X = np.stack(cols, axis=1)
        sol, *_ = np.linalg.lstsq(X[out], fs[out], rcond=None)
        trend[m] = X @ sol
        orders[int(s)] = order
    return trend, orders


def visit_sigma(t, flat, intr, vid):
    """Per-visit white noise: the point-to-point scatter outside the transit"""
    sig = np.full(len(t), np.nan)
    for s in np.unique(vid):
        m = (vid == s) & np.isfinite(flat)
        mm = m & ~intr
        if mm.sum() < 20:
            mm = m
        sig[m] = _p2p(flat[mm]) if mm.sum() > 10 else np.nan
    return sig


def _binned_z(t, flat, sig, intr, vid, bin_d):
    """Per visit: the out-of-transit residuals binned to bin_d, in units of their white-noise error (bins of >= 3
    points)"""
    zs = {}
    for s in np.unique(vid):
        m = (vid == s) & ~intr & np.isfinite(flat) & np.isfinite(sig) & (sig > 0)
        if m.sum() < 20:
            continue
        r = (flat[m] - np.median(flat[m])) / sig[m]
        key = np.floor((t[m] - t[m].min()) / bin_d).astype(np.int64)
        _, inv, cnt = np.unique(key, return_inverse=True, return_counts=True)
        zs[s] = np.bincount(inv, weights=r)[cnt >= 3] / np.sqrt(cnt[cnt >= 3])
    return zs


def visit_beta(t, flat, sig, intr, vid, bin_d, min_bins=6, cad_d=60 / 86400):
    """Red-noise factor of every visit: the rms of its out-of-transit residuals binned to bin_d (at least 4 cadences),
    in units of their white-noise error (Pont, Zucker & Queloz 2006; Pandora's beta), >= 1. Visits with fewer than
    min_bins bins take the value pooled over all visits. Where all visits together give 10 bins or fewer (transits
    long against the visits' baselines: Kepler-51 d, T14 8.5 h), the bins are halved, down to 15 min, before
    falling back to 1. Returned per point, and the pooled value."""
    bin_d = max(bin_d, 4 * cad_d)
    floor = max(15 / 1440, 4 * cad_d)
    while True:
        zs = _binned_z(t, flat, sig, intr, vid, bin_d)
        n = sum(len(z) for z in zs.values())
        if n > 10 or bin_d / 2 < floor:
            break
        bin_d /= 2
    allz = np.concatenate(list(zs.values())) if zs else np.zeros(0)
    pooled = max(1.0, float(np.sqrt(np.mean(allz ** 2)))) if len(allz) > 10 else 1.0
    beta = np.full(len(t), pooled)
    for s in np.unique(vid):
        z = zs.get(s, np.zeros(0))
        if len(z) >= min_bins:
            beta[vid == s] = max(1.0, float(np.sqrt(np.mean(z ** 2))))
    return beta, pooled


def prepare_lightcurve(time, flux, t0, period, duration, mask=None, window=None, method=None, fit_halfwidth=None,
                       inflate_beta=True, noise=None, priors=None, sysmodel=None):
    """pandoramoon.prepare_lightcurve for JWST visits (installed in its place for EXOMOONS_RUN=jwst; same arguments
    and returned dict). The transit is masked over mask x T14 (default 1.2: the per-visit polynomial is not robust
    to unmasked ingress points as the biweight is); sysmodel: linear (default), quadratic, ramp, biweight (window x
    T14, default 3). The screening reruns pass other values through search.prep_kw_for's keyword arguments."""
    import pandoramoon as pandora
    mask = 1.2 if mask is None else float(mask)
    sysmodel = sysmodel or ("biweight" if method in ("biweight", "cosine") else "linear")
    window = 3.0 if window is None else float(window)
    t = np.asarray(time, float)
    f = np.asarray(flux, float)
    ok = np.isfinite(t) & np.isfinite(f)
    t, f = t[ok], f[ok]
    o = np.argsort(t)
    t, f = t[o], f[o]
    ph = (t - t0 + 0.5 * period) % period - 0.5 * period
    msk = np.abs(ph) < 0.5 * mask * duration
    trend, orders = baseline_trend(t, f, msk, sysmodel, window * duration)
    if (mask != 1.2 or sysmodel != "linear") and np.any(msk & ~np.isfinite(trend)):
        # a screening variant (wider mask, other model) that leaves a transit segment without enough out-of-transit
        # data cannot be computed there: "not run" for the screening (vet catches FloatingPointError), not a failure
        raise FloatingPointError(f"{sysmodel} model with mask {mask} T14: a transit segment has too few points outside")
    flat = f / trend
    reach = pandora.moon_reach(per_bary=period, priors=priors)
    if fit_halfwidth is not None:
        half = float(fit_halfwidth)
    else:
        half = max((0.5 * mask + 1.0) * duration, reach + duration)
    win = (np.abs(ph) < half) & np.isfinite(flat)
    cad = float(np.median(np.diff(t))) if len(t) > 1 else 60 / 86400
    in_tr = np.abs(ph) < 0.5 * duration + cad
    vid = visit_ids(t)
    sig_t = visit_sigma(t, flat, in_tr, vid)
    beta_t, beta_pool = visit_beta(t, flat, sig_t, in_tr, vid, duration / 4, cad_d=cad)
    win &= np.isfinite(sig_t)
    beta = float(np.median(beta_t[win])) if win.any() else beta_pool  # the fit windows' typical value (reported)
    warn = []
    if beta > 2.0:
        warn.append(f"red-noise factor beta = {beta:.2f} (> 2.0): strong correlated noise in the visits' residuals")
    err = sig_t[win] * (beta_t[win] if inflate_beta else 1.0)
    epochs = np.unique(np.round((t[win] - t0) / period).astype(int))
    return dict(time=t[win], flux=flat[win], flux_err=err, sigma=float(np.nanmedian(sig_t)), beta=beta, noise="visit",
                sigma_t=sig_t[win], moon_reach=reach, epochs=epochs.tolist(), time_all=t, flux_all=f, trend=trend,
                flat=flat, in_window=win, warnings=warn,
                settings=dict(mask=mask, window=window, method=sysmodel, fit_halfwidth=half, duration=duration,
                              inflate_beta=inflate_beta, noise="visit", sysmodel=sysmodel,
                              orders=";".join(f"{k}:{v}" for k, v in orders.items())))


def install():
    """Use this module's prepare_lightcurve wherever the pipeline calls pandoramoon.prepare_lightcurve, and its
    per-transit baseline minimum (EXOMOONS_RUN=jwst only; called by search on import)."""
    import pandoramoon as pandora
    from . import transit as tr
    if getattr(pandora, "_exomoons_jwst", False):
        return
    pandora._prepare_lightcurve_orig = pandora.prepare_lightcurve
    pandora.prepare_lightcurve = prepare_lightcurve
    pandora._exomoons_jwst = True
    tr.MIN_BASELINE_D = MIN_BASELINE_D


# ------------------------------------------------------------------------------------------------ first pass

def first_pass_trend(lcd, pl, durs, clip_run_max_s=None, mask=None):
    """search.first_pass_trend for JWST: the per-segment linear baseline with every known transit masked, the per-visit
    robust scatter, and the same rejection of cadences > 5 sigma above the trend (runs longer than clip_run_max_s
    kept). mask: the transits to mask (measured_mask, second pass); default the catalog ephemerides with twice their
    uncertainty (at most 1 h: a wider mask would cover whole visits)."""
    from . import search
    from . import transit as tr
    t = lcd.time
    if mask is None:
        mask = np.zeros(len(t), bool)
        for p in pl.itertuples():
            sp = min(p.sigma_t_pred_hr / 24, 1 / 24) if np.isfinite(p.sigma_t_pred_hr) else 1 / 24
            hw = 0.75 * durs[p.pid] + 2 * sp
            if hw < 0.25 * p.period:
                mask |= np.abs(tr.phase(t, p.t0, p.period)) < hw
    trend, _ = baseline_trend(t, lcd.flux, mask, "linear")
    flat0 = lcd.flux / trend
    sig0 = search.sector_sigma(lcd.sector, flat0, mask)
    # visits too short for sector_sigma's 50 points: their own point-to-point scatter
    for s in np.unique(lcd.sector):
        m = lcd.sector == s
        if not np.isfinite(sig0[m]).any():
            sig0[m] = _p2p(flat0[m])
    ok0 = np.isfinite(flat0) & np.isfinite(sig0) & (sig0 > 0) & (flat0 < 1 + 5 * np.nan_to_num(sig0, nan=1))
    if clip_run_max_s is not None:
        ok0 = ok0 | (search.long_runs(t, lcd.cadence_s, flat0, sig0, clip_run_max_s) & np.isfinite(flat0))
    return flat0, sig0, ok0


def measured_mask(lcd, pl, durs, flat0, sig0, ok0, fits):
    """Transit masks at the measured transit times: for every fitted planet, each covered transit's mid-time is fitted
    with the planet's template (search range +-0.75 T14, at most 6 h) and masked over +-(0.75 T14 + 15 min); a
    transit that cannot be measured is masked at the linear ephemeris over +-(0.75 T14 + 30 min). Planets without a
    fit keep the catalog mask if their ephemeris is precise (as the siblings' exclusion in search.fit_planets).
    Returns (mask, {pid: measured mid-times})."""
    from . import transit as tr
    t, cad = lcd.time, lcd.cadence_s
    mask = np.zeros(len(t), bool)
    tc_meas = {}
    for p in pl.itertuples():
        g, why = fits.get(p.pid, (None, ""))
        if g is None or why != "ok":
            sq = p.sigma_t_pred_hr / 24 if np.isfinite(p.sigma_t_pred_hr) else 0.1
            hw = 0.75 * durs[p.pid] + 2 * sq
            if 3 * sq < 0.5 * durs[p.pid] and hw < 0.25 * p.period:
                mask |= np.abs(tr.phase(t, p.t0, p.period)) < hw
            continue
        T14 = g["T14"]
        half = 0.5 * T14 + max(T14, MIN_BASELINE_D)
        rng = min(0.75 * T14, 0.25)
        ph = tr.phase(t, g["T0"], g["P"])
        ep = np.round((t - g["T0"]) / g["P"]).astype(int)
        intr = np.abs(ph) < 0.5 * T14 + rng
        tmpl = tr.Template(g, np.unique(cad))
        tcs = []
        for n in np.unique(ep[intr]):
            tc0 = g["T0"] + n * g["P"]
            m = ok0 & np.isfinite(flat0) & np.isfinite(sig0) & (np.abs(t - tc0) < half + rng)
            res = None
            if m.sum() >= tr.MIN_PTS_TRANSIT:
                try:
                    res = tr.fit_single(t[m], flat0[m], sig0[m], cad[m], tmpl, tc0, half + rng, rng)
                except (ValueError, np.linalg.LinAlgError):
                    res = None
            if res is not None and res["delta"] > 3 * res["delta_err"] and not res["at_edge"]:
                tcs.append(float(res["Tc"]))
                # the fitted stretch widens the mask for long transits, at most 1.3x: a moon's dip beside the
                # transit can pull the stretch to 2.5 and the mask over the whole visit (end-to-end injections)
                mask |= np.abs(t - res["Tc"]) < 0.75 * T14 * min(max(res["s"], 1.0), 1.3) + 15 / 1440
            else:
                mask |= np.abs(t - tc0) < 0.75 * T14 + 30 / 1440
        tc_meas[p.pid] = tcs
    return mask, tc_meas


def single_visit_period(p, g, t):
    """With one JWST transit the period is not measured: the catalog's period and error replace the fit's."""
    from . import transit as tr
    intr = np.abs(tr.phase(t, g["T0"], g["P"])) < 0.5 * g["T14"]
    n_ep = len(np.unique(np.round((t[intr] - g["T0"]) / g["P"])))
    if n_ep <= 1:
        g = dict(g, P=float(p.period), P_err=float(p.period_err) if np.isfinite(p.period_err) and p.period_err > 0
                 else 1e-4 * float(p.period), P_fit_note="single JWST transit: catalog period")
    return g


# ------------------------------------------------------------------------------------------------ mode correction

def mode_labels(lcd):
    prod = dict(lcd.meta.get("sectors", []))
    return np.array([prod.get(int(s), "?") for s in lcd.sector], dtype=object)


def mode_correct(lcd, flat, sig, ok, fits, pl):
    """One transit shape across instrument modes (module docstring). Returns (lcd, info) in dilution.correct's
    format: info['dil_applied'] says whether anything changed; dil_groups lists every mode's radius ratio over the
    global one and its limb darkening. Each mode's fit leaves out the siblings' transits (LHS 1140 c on b in one SOSS
    visit made SOSS too deep, and the correction then moved every other SOSS visit the wrong way)."""
    from scipy.optimize import least_squares
    from . import transit as tr
    from .physics import q_to_u, u_to_q
    info = dict(dil_checked=True, dil_applied=False, dil_planet="", dil_ref="global fit", dil_groups="",
                dil_rescaled="", dil_dropped="")
    lab = mode_labels(lcd)
    if len(set(lab)) < 2:
        return lcd, info
    flux = lcd.flux.copy()
    desc, changed = [], []
    # the transits of every fitted planet (linear ephemeris and measured times), to keep siblings out of each fit
    tmask = {}
    for pid, (g, why) in fits.items():
        if g is None or why != "ok":
            continue
        m = np.abs(tr.phase(lcd.time, g["T0"], g["P"])) < 0.75 * g["T14"] + 0.02
        for tc in g.get("tc_meas", []):
            m |= np.abs(lcd.time - tc) < 0.75 * g["T14"] + 0.01
        tmask[pid] = m
    for pid, (g, why) in fits.items():
        if g is None or why != "ok":
            continue
        ph = tr.phase(lcd.time, g["T0"], g["P"])
        sib = np.zeros(len(ph), bool)
        for q, m in tmask.items():
            if q != pid:
                sib |= m
        near = (ok & ~sib & np.isfinite(flat) & np.isfinite(sig)
                & (np.abs(ph) < 0.5 * g["T14"] + max(g["T14"], MIN_BASELINE_D)))
        intr = near & (np.abs(ph) < 0.5 * g["T14"])
        modes = [mo for mo in sorted(set(lab[intr])) if (intr & (lab == mo)).sum() >= 10]
        if len(modes) < 2:
            continue
        for mo in modes:
            m = near & (lab == mo)
            t, y, e, cad = lcd.time[m], flat[m], sig[m], lcd.cadence_s[m]
            # in-transit coverage of this mode: at least half a transit, ingress or egress included
            if (np.abs(tr.phase(t, g["T0"], g["P"])) < 0.5 * g["T14"]).sum() * np.median(cad) / 86400 < 0.5 * g["T14"]:
                continue
            model = tr.Model(t, cad)
            q10, q20 = u_to_q(g["u1"], g["u2"])

            def resid(x):
                u1, u2 = q_to_u(x[1], x[2])
                return (y - x[3] * model(g["T0"], g["P"], x[0], g["aR"], g["b"], u1, u2)) / e

            lo, hi = np.array([0.5 * g["k"], 0, 0, 0.98]), np.array([1.5 * g["k"], 1, 1, 1.02])
            x0 = np.clip([g["k"], q10, q20, 1.0], lo + 1e-6, hi - 1e-6)
            try:
                r = least_squares(resid, x0, bounds=(lo, hi), x_scale=[g["k"] / 100, 0.05, 0.05, 1e-4], max_nfev=200)
            except ValueError:
                continue
            k_m, q1, q2 = r.x[:3]
            if np.any(np.abs(r.x - lo) < 1e-3 * (hi - lo)) or np.any(np.abs(r.x - hi) < 1e-3 * (hi - lo)):
                desc.append(f"{pid}|{mo}:at a bound, not corrected")
                continue
            u1, u2 = q_to_u(q1, q2)
            sel = lab == mo
            ts, cs = lcd.time[sel], lcd.cadence_s[sel]
            inside = np.abs(tr.phase(ts, g["T0"], g["P"])) < 0.6 * g["T14"] + 2 * cs / 86400
            if not inside.any():
                continue
            mt = tr.Model(ts[inside], cs[inside])
            m_mode = mt(g["T0"], g["P"], k_m, g["aR"], g["b"], u1, u2)
            m_glob = mt(g["T0"], g["P"], g["k"], g["aR"], g["b"], g["u1"], g["u2"])
            idx = np.flatnonzero(sel)[inside]
            flux[idx] += (m_glob - m_mode) * (flux[idx] / np.where(flat[idx] > 0, flat[idx], 1.0))
            desc.append(f"{pid}|{mo}:k{k_m / g['k']:.4f},u{u1:.2f}/{u2:.2f}")
            changed.append(mo)
        info["dil_planet"] = info["dil_planet"] or pid
    if not desc:
        return lcd, info
    out = lcd.select(np.ones(len(lcd.time), bool))
    out.flux = np.where(np.isfinite(flux), flux, lcd.flux)
    info.update(dil_applied=True, dil_groups="; ".join(desc), dil_rescaled="; ".join(sorted(set(changed))))
    return out, info


if __name__ == "__main__":
    cmd = sys.argv[1]
    if cmd == "catalog":
        catalog()
    elif cmd == "download":
        download(int(sys.argv[2]) if len(sys.argv) > 2 else 4)
    else:
        raise SystemExit(__doc__)
