"""Multi-instrument exomoon study (run with EXOMOONS_RUN=multi; results in results_multi/).

Systems whose transits were observed by several independent instruments: Kepler, K2, TESS, CoRoT, CHEOPS and JWST
light curves plus ExoClock's ground-based mid-transit times. A moon is the same body whichever telescope looks at
it, while instrument noise (pointing jitter, roll-angle systematics, apertures, contamination, detector ramps) is
not shared, so the tests here ask whether a signal found with one instrument is reproduced by the others.

Stages (python -m exomoons.multi <stage>):
  census   one row per planet: which instruments covered its transits (results_multi/coverage.csv)
  sample   the planets whose transits >= 2 instruments detect (results_multi/sample.csv)
  fetch    k2 | cheops | jwst | exoclock | kepler: download the sample's data into data/multi/ (resumable)
"""
import json
import re
import sys

import numpy as np
import pandas as pd
from astropy import units as u
from astropy.coordinates import SkyCoord

from .config import BKJD0, BTJD0, CATALOGS, DATA, ROOT
from .physics import AU, HILL_STABLE_FRACTION, M_EARTH, M_SUN, R_EARTH, R_SUN, mass_from_radius, semi_major_axis

OUT = ROOT / "results_multi"
MDATA = DATA / "multi"  # downloaded data of this study (untrusted input), one folder per instrument
INSTRUMENTS = ["kepler", "k2", "tess", "corot", "cheops", "jwst", "exoclock"]
PHOTOMETRIC = ["kepler", "k2", "tess", "corot", "cheops", "jwst"]  # ExoClock contributes mid-transit times only
MATCH_ARCSEC = 30.0   # planets of one host matched across catalogs; high-proper-motion M dwarfs move 10-20"
PERIOD_TOL = 0.005    # ... and their periods must agree to 0.5 %


# ------------------------------------------------------------------------------------------------ catalogs

def _int(x):
    try:
        return int(x) if np.isfinite(float(x)) else 0
    except (TypeError, ValueError):
        return 0


def _norm(name):
    return re.sub(r"[\s\-_]", "", str(name)).lower()


def load_sources():
    """Planet rows from every catalog the earlier runs used, plus K2 and ExoClock. Times in BTJD."""
    rows = []
    tess = pd.read_csv(ROOT / "results_all2_rerun" / "planets.csv")
    tess["src"] = "tess_catalog"
    rows.append(tess)
    kep = pd.read_csv(ROOT / "results_kepler2_rerun" / "planets.csv")
    kep = kep.rename(columns={"tic": "kic"})
    kep["src"] = "kepler_catalog"
    rows.append(kep)
    cor = pd.read_csv(ROOT / "results_corot" / "planets.csv").rename(columns={"tic": "corot_id"})
    cor["src"] = "corot_catalog"
    rows.append(cor)
    k2 = pd.read_csv(CATALOGS / "multi_nea_k2pandc.csv")
    k2 = k2[k2.disposition.isin(["CONFIRMED", "CANDIDATE"]) & (k2.pl_orbper > 0) & k2.pl_tranmid.notna()]
    # one row per planet (confirmed: by name; candidates: by candidate id), the archive's default solution first
    k2["key"] = np.where(k2.disposition == "CONFIRMED", k2.pl_name, k2.epic_candname)
    k2 = k2[k2.key.notna()].sort_values("default_flag", ascending=False).drop_duplicates("key")
    # k2pandc also lists planets of K2 stars known only from radial velocities (WASP-47 c): confirmed planets must
    # be in the archive's transiting-planet table
    trans = set(pd.read_csv(CATALOGS / "nea_pscomppars_transiting.csv").pl_name.map(_norm))
    k2 = k2[(k2.disposition != "CONFIRMED") | k2.pl_name.map(_norm).isin(trans)]
    rows.append(pd.DataFrame(dict(
        pid=k2.pl_name, pl_name=np.where(k2.disposition == "CONFIRMED", k2.pl_name, ""), disp=k2.disposition,
        epic=k2.epic_hostname.str.replace("EPIC", "").str.strip().astype(np.int64), k2_campaigns=k2.k2_campaigns,
        period=k2.pl_orbper, t0=k2.pl_tranmid - BTJD0, ra=k2.ra, dec=k2.dec, src="k2_catalog")))
    ex = json.load(open(CATALOGS / "multi_exoclock_planets.json"))
    erows = []
    for v in ex.values():
        try:
            c = SkyCoord(v["ra_j2000"], v["dec_j2000"], unit=(u.hourangle, u.deg))
        except (ValueError, KeyError, TypeError):
            continue
        erows.append(dict(pid=v["name"], exoclock_name=v["name"], pl_name=v["name"], period=v["ephem_period"],
                          period_err=v["ephem_period_e1"], t0=v["ephem_mid_time"] - BTJD0,
                          t0_err=v["ephem_mid_time_e1"], dur_hr=v["duration_hours"], ra=c.ra.deg, dec=c.dec.deg,
                          n_exoclock=int(v["exoclock_observations"]), n_etd=int(v["etd_observations"]),
                          n_literature=int(v["literature_midtimes"]), n_space_exoclock=int(v["space_observations"]),
                          exoclock_priority=v["priority"], src="exoclock"))
    rows.append(pd.DataFrame(erows))
    return rows


def unify(sources):
    """Merge catalog rows describing the same planet (host within MATCH_ARCSEC, period within PERIOD_TOL).
    The TESS catalog (TOIs + confirmed planets) is the base; Kepler, CoRoT, K2 and ExoClock rows join it or add
    planets of their own."""
    base = sources[0].copy()
    base["uid"] = np.arange(len(base))
    base["pid_tess_catalog"] = base["pid"]
    for extra in sources[1:]:
        cb = SkyCoord(base.ra.values * u.deg, base.dec.values * u.deg)
        ce = SkyCoord(extra.ra.values * u.deg, extra.dec.values * u.deg)
        idx_e, idx_b, sep, _ = cb.search_around_sky(ce, MATCH_ARCSEC * u.arcsec)
        best = {}
        name_b = base.pl_name.fillna("").map(_norm).values
        name_e = (extra.pl_name if "pl_name" in extra else extra.pid).fillna("").map(_norm).values
        for ie, ib, s in zip(idx_e, idx_b, sep.arcsec):
            pe, pb = extra.period.values[ie], base.period.values[ib]
            rel = abs(pe / pb - 1)
            if name_e[ie] and name_e[ie] == name_b[ib]:
                rel = -1.0  # same confirmed planet name near the same position: a match whatever the periods say
            if rel < PERIOD_TOL and (ie not in best or rel < best[ie][1]):
                best[ie] = (ib, rel)
        cols = [c for c in extra.columns if c not in ("pid", "src")]
        new = []
        for ie in range(len(extra)):
            r = extra.iloc[ie]
            if ie in best:
                ib = best[ie][0]
                for c in cols:
                    if c not in base.columns:
                        base[c] = np.nan if pd.api.types.is_numeric_dtype(extra[c]) else None
                    cur = base.at[base.index[ib], c]
                    if c in ("ra", "dec", "period", "t0", "t0_err", "period_err"):
                        continue  # keep the base ephemeris here; the best one is chosen in best_ephemeris
                    if cur is None or (isinstance(cur, float) and np.isnan(cur)) or cur == "":
                        base.at[base.index[ib], c] = r[c]
                key = extra.src.iloc[0]
                if f"pid_{key}" not in base.columns:
                    base[f"pid_{key}"] = None
                base.at[base.index[ib], f"pid_{key}"] = r["pid"]
                base.at[base.index[ib], f"eph_{key}"] = json.dumps(
                    [float(r.period), float(r.t0), float(r.get("period_err", np.nan)), float(r.get("t0_err", np.nan))])
            else:
                new.append(r)
        if new:
            add = pd.DataFrame(new)
            add[f"pid_{extra.src.iloc[0]}"] = add["pid"]
            add["uid"] = np.arange(len(add)) + base.uid.max() + 1
            base = pd.concat([base, add], ignore_index=True)
    return base


def ephemerides(p):
    """Every (period, t0 [BTJD], period_err, t0_err) the catalogs list for the planet."""
    cands = [(p.period, p.t0, p.get("period_err", np.nan), p.get("t0_err", np.nan))]
    for k in p.index:
        if k.startswith("eph_") and isinstance(p[k], str):
            cands.append(tuple(json.loads(p[k])))
    return cands


def best_ephemeris(p, t_ref=3000.0, cands=None):
    """(period, t0 [BTJD], period_err, t0_err) predicting transits near t_ref [BTJD] most precisely among the
    catalogs that list the planet (default: the TESS era)."""
    cands = ephemerides(p) if cands is None else cands
    best, best_s = None, np.inf
    for P, T0, Pe, Te in cands:
        if not (np.isfinite(P) and P > 0 and np.isfinite(T0)):
            continue
        Pe = Pe if np.isfinite(Pe) and Pe > 0 else 1e-4 * P
        Te = Te if np.isfinite(Te) and Te > 0 else 0.01
        n = np.round((t_ref - T0) / P)
        s = np.hypot(Te, n * Pe)
        if s < best_s:
            best, best_s = (P, T0, Pe, Te), s
    return best


def predicted_sigma(eph, t):
    P, T0, Pe, Te = eph
    n = np.round((t - T0) / P)
    return np.hypot(Te, n * Pe)


def transits_in_windows(eph, dur_d, starts, ends, min_frac=0.5):
    """Indices of windows [start, end] (BTJD) holding >= min_frac of a predicted transit; also returns the
    predicted time error at each one (large errors make the coverage uncertain)."""
    P, T0, _, _ = eph
    hit, sig = [], []
    for i, (a, b) in enumerate(zip(starts, ends)):
        n0, n1 = int(np.ceil((a - dur_d - T0) / P)), int(np.floor((b + dur_d - T0) / P))
        for n in range(n0, n1 + 1):
            tc = T0 + n * P
            lo, hi = max(a, tc - dur_d / 2), min(b, tc + dur_d / 2)
            if hi - lo >= min_frac * dur_d:
                hit.append(i)
                sig.append(predicted_sigma(eph, tc))
                break
    return hit, sig


def load_cheops_visits():
    d = json.load(open(CATALOGS / "cheops_visits_dace.json"))["parameters"]
    cols = {}
    for c in d:
        for k in ("intValues", "doubleValues", "stringValues", "boolValues", "longValues"):
            if c.get(k):
                cols[c["variableName"]] = c[k]
    v = pd.DataFrame(cols)
    for c in ("bjd_start", "bjd_end", "ra_deg", "dec_deg"):
        v[c] = pd.to_numeric(v[c], errors="coerce")
    v = v[v.bjd_start.notna() & v.ra_deg.notna()].reset_index(drop=True)
    # DACE lists every pipeline version of a visit (CH_PR..._TG..._V0200, _V0300, ...): the same photons; keep
    # the latest reduction only, or the visit would count twice in the timing
    v["visit_base"] = v.file_key.str.replace(r"_V\d+$", "", regex=True)
    v["version"] = v.file_key.str.extract(r"_V(\d+)$")[0].astype(float)
    v = v.sort_values(["visit_base", "version", "data_arch_rev"], ascending=False).drop_duplicates("visit_base")
    v = v.reset_index(drop=True)
    v["t_start"] = v.bjd_start - BTJD0
    v["t_end"] = v.bjd_end - BTJD0
    return v


def load_jwst_obs():
    j = pd.read_csv(CATALOGS / "multi_jwst_tso_obs.csv")
    j["t_start"] = j.t_min + 2400000.5 - BTJD0  # MJD (UTC) -> BTJD within the ~8-min light-travel term
    j["t_end"] = j.t_max + 2400000.5 - BTJD0
    return j


def moon_room(p):
    """Ratio of the Hill-stable moon zone (0.49 R_Hill) to the Roche distance (2.5 R_p), from catalog values.
    The search's rule (search.moon_room): moon tests need a ratio > 1.5."""
    rs = p.rs if p.rs > 0 else 1.0
    ms = p.ms if p.ms > 0 else max(rs, 0.1) ** 1.25
    rp = p.rp_re if p.rp_re > 0 else np.nan
    mp = p.mp_me if p.mp_me > 0 else float(mass_from_radius(rp))
    a = semi_major_axis(p.period, ms)
    r_hill = a * (mp * M_EARTH / (3 * ms * M_SUN)) ** (1 / 3)
    return HILL_STABLE_FRACTION * r_hill / (2.5 * rp * R_EARTH), a / AU


def census():
    OUT.mkdir(exist_ok=True)
    pl = unify(load_sources())
    # identifiers and per-instrument coverage
    tman = pd.read_csv(ROOT / "results_all2_rerun" / "lightcurve_manifest.csv")
    tman = tman[tman.status == "ok"]
    t_sec = tman.groupby("tic").sector.nunique()
    kman = pd.read_csv(DATA / "manifest_kepler.csv")
    k_q = kman[kman.status == "ok"].groupby("tic").sector.nunique()
    cman = pd.read_csv(DATA / "manifest_corot.csv")
    c_run = cman[cman.status == "ok"].groupby("tic").run.nunique()
    koi = pd.read_csv(CATALOGS / "kepler_koi_cumulative.csv")
    koi_c = SkyCoord(koi.ra.values * u.deg, koi.dec.values * u.deg)
    chv = load_cheops_visits()
    chv = chv[chv.status_published.astype(bool) & chv.db_lc_available.astype(bool)].reset_index(drop=True)
    ch_c = SkyCoord(chv.ra_deg.values * u.deg, chv.dec_deg.values * u.deg)
    jw = load_jwst_obs()
    jw = jw[jw.dataRights == "PUBLIC"].reset_index(drop=True)
    jw_c = SkyCoord(jw.s_ra.values * u.deg, jw.s_dec.values * u.deg)
    pc = SkyCoord(pl.ra.values * u.deg, pl.dec.values * u.deg)

    # Kepler ids for planets the Kepler catalog did not list (e.g. TOIs or confirmed planets on KOI stars)
    ip, ik, _, _ = pc.search_around_sky(koi_c, 4 * u.arcsec)
    kic_by_pos = {}
    for a, b in zip(ik, ip):
        kic_by_pos.setdefault(a, int(koi.kepid.values[b]))
    pl["kic"] = [p.kic if np.isfinite(p.kic) else kic_by_pos.get(i, np.nan) for i, p in enumerate(pl.itertuples())]

    i_ch_p, i_ch_v, _, _ = ch_c.search_around_sky(pc, MATCH_ARCSEC * u.arcsec)
    ch_by_p = pd.Series(i_ch_v).groupby(i_ch_p).apply(list).to_dict()
    i_jw_p, i_jw_v, _, _ = jw_c.search_around_sky(pc, MATCH_ARCSEC * u.arcsec)
    jw_by_p = pd.Series(i_jw_v).groupby(i_jw_p).apply(list).to_dict()

    recs = []
    for i, p in pl.iterrows():
        eph = best_ephemeris(p)
        if eph is None:
            continue
        dur = (p.dur_hr / 24) if np.isfinite(p.get("dur_hr", np.nan)) and p.dur_hr > 0 else 0.1
        r = dict(uid=p.uid, pid=p.pid, pl_name=p.get("pl_name") or "", disp=p.get("disp"), period=eph[0],
                 ephs=json.dumps([[float(x) for x in e] for e in ephemerides(p)]), mp_source=p.get("mp_source"),
                 depth_ppm=p.get("depth_ppm"), logg=p.get("logg"), toi=p.get("toi"),
                 t0=eph[1], period_err=eph[2], t0_err=eph[3], dur_hr=24 * dur, rp_re=p.get("rp_re"),
                 mp_me=p.get("mp_me"), rs=p.get("rs"), ms=p.get("ms"), teff=p.get("teff"), tmag=p.get("tmag"),
                 ra=p.ra, dec=p.dec, tic=p.get("tic"), kic=p.kic, epic=p.get("epic"), corot_id=p.get("corot_id"),
                 exoclock_name=p.get("exoclock_name"),
                 **{f"pid_{k}": p.get(f"pid_{k}") for k in ("tess_catalog", "kepler_catalog", "corot_catalog",
                                                             "k2_catalog", "exoclock")})
        # TESS: sectors with light curves in the reference TESS run
        r["n_tess"] = int(t_sec.get(int(p.tic), 0)) if np.isfinite(p.get("tic", np.nan)) else 0
        # Kepler: quarters downloaded locally, else whether the star is a KOI host (data exist at MAST)
        if np.isfinite(p.kic):
            r["n_kepler"] = int(k_q.get(int(p.kic), 0))
            r["kepler_local"] = r["n_kepler"] > 0
            if not r["kepler_local"]:
                r["n_kepler"] = -1  # Kepler target, light curves not downloaded yet
        else:
            r["n_kepler"], r["kepler_local"] = 0, False
        r["n_k2"] = len(str(p.k2_campaigns).split(",")) if isinstance(p.get("k2_campaigns"), str) else 0
        r["k2_campaigns"] = p.get("k2_campaigns") if r["n_k2"] else ""
        r["n_corot"] = int(c_run.get(int(p.corot_id), 0)) if np.isfinite(p.get("corot_id", np.nan)) else 0
        # CHEOPS / JWST: public visits holding at least half of a predicted transit
        vis = ch_by_p.get(i, [])
        if vis:
            sub = chv.iloc[vis]
            hit, sig = transits_in_windows(eph, dur, sub.t_start.values, sub.t_end.values)
            r["n_cheops"] = len(hit)
            r["cheops_visits"] = ";".join(sub.file_key.values[hit])
            r["cheops_sig_pred_hr"] = 24 * max(sig) if sig else np.nan
        else:
            r["n_cheops"] = 0
        vis = jw_by_p.get(i, [])
        if vis:
            sub = jw.iloc[vis]
            hit, sig = transits_in_windows(eph, dur, sub.t_start.values, sub.t_end.values)
            r["n_jwst"] = len(hit)
            r["jwst_obs"] = ";".join(sub.obs_id.values[hit])
            r["jwst_sig_pred_hr"] = 24 * max(sig) if sig else np.nan
            r["n_jwst_any"] = len(sub)
        else:
            r["n_jwst"], r["n_jwst_any"] = 0, 0
        n_ground = sum(_int(p.get(k)) for k in ("n_exoclock", "n_etd"))
        r["n_exoclock"] = n_ground if isinstance(p.get("exoclock_name"), str) else 0
        r["n_literature_times"] = _int(p.get("n_literature")) if isinstance(p.get("exoclock_name"), str) else 0
        room, a_au = moon_room(pd.Series(dict(rs=r["rs"], ms=r["ms"], rp_re=r["rp_re"], mp_me=r["mp_me"],
                                              period=r["period"])))
        r["moon_room"], r["a_au"] = room, a_au
        recs.append(r)
    cov = pd.DataFrame(recs)
    dup = cov.pid.duplicated(keep=False)
    cov.loc[dup, "pid"] = cov.loc[dup, "pid"] + " #" + cov.loc[dup].groupby("pid").cumcount().add(1).astype(str)
    cov["n_instr"] = sum((cov[f"n_{k}"] != 0).astype(int) for k in INSTRUMENTS)
    cov["n_phot_instr"] = sum((cov[f"n_{k}"] != 0).astype(int) for k in PHOTOMETRIC)
    cov["instruments"] = cov.apply(lambda r: "+".join(k for k in INSTRUMENTS if r[f"n_{k}"] != 0), axis=1)
    cov = cov.sort_values(["n_instr", "n_phot_instr"], ascending=False)
    cov.to_csv(OUT / "coverage.csv", index=False)
    multi = cov[cov.n_instr >= 2]
    print(f"planets: {len(cov)}; with >= 2 instruments: {len(multi)}; >= 2 photometric: "
          f"{(cov.n_phot_instr >= 2).sum()}; >= 3 instruments: {(cov.n_instr >= 3).sum()}")
    print("instrument counts (planets with data):", {k: int((cov[f'n_{k}'] != 0).sum()) for k in INSTRUMENTS})
    print("with moon room (> 1.5):", int((multi.moon_room > 1.5).sum()), "of the >= 2 instrument planets")
    print(multi.instruments.value_counts().head(30).to_string())
    return cov


# ------------------------------------------------------------------------------------------------ sample

def useful_coverage(cov):
    """Which instruments detect each planet's transit: TESS / Kepler / CoRoT with a global-fit SNR >= 7 in the
    earlier runs (Kepler: the KOI table's SNR where our run did not fit it), every K2 planet (found in K2 data),
    every CHEOPS / JWST visit holding a predicted transit (targeted observations), ExoClock with >= 3 ground-based
    mid-transit times."""
    ts = pd.read_csv(ROOT / "results_all2_rerun" / "search_results.csv", usecols=["pid", "g_snr"])
    ks = pd.read_csv(ROOT / "results_kepler2" / "search_results.csv", usecols=["pid", "g_snr"])
    kp = pd.read_csv(ROOT / "results_kepler2_rerun" / "planets.csv", usecols=["pid", "koi_snr"])
    cs = pd.read_csv(ROOT / "results_corot" / "search_results.csv", usecols=["pid", "g_snr"])
    c = cov.copy()
    c["snr_tess"] = c.pid_tess_catalog.map(ts.set_index("pid").g_snr)
    c["snr_kepler"] = c.pid_kepler_catalog.map(ks.set_index("pid").g_snr).fillna(
        c.pid_kepler_catalog.map(kp.set_index("pid").koi_snr))
    c["snr_corot"] = c.pid_corot_catalog.map(cs.set_index("pid").g_snr)
    use = pd.DataFrame(index=c.index)
    use["kepler"] = (c.n_kepler != 0) & ((c.snr_kepler >= 7) | c.snr_kepler.isna())
    use["k2"] = c.n_k2 > 0
    use["tess"] = (c.n_tess > 0) & (c.snr_tess >= 7)
    use["corot"] = (c.n_corot > 0) & (c.snr_corot >= 7)
    use["cheops"] = c.n_cheops > 0
    use["jwst"] = c.n_jwst > 0
    use["exoclock"] = c.n_exoclock >= 3
    for k in INSTRUMENTS:
        c[f"use_{k}"] = use[k]
    c["n_use"] = use.sum(axis=1)
    c["use"] = use.apply(lambda r: "+".join(k for k in INSTRUMENTS if r[k]), axis=1)
    return c


def sample():
    cov = useful_coverage(pd.read_csv(OUT / "coverage.csv"))
    s = cov[cov.n_use >= 2].copy()
    s["room"] = s.moon_room > 1.5
    s.to_csv(OUT / "sample.csv", index=False)
    print(f"sample: {len(s)} planets (>= 3 instruments: {(s.n_use >= 3).sum()}, >= 4: {(s.n_use >= 4).sum()}); "
          f"moon room: {s.room.sum()}")
    return s


# ------------------------------------------------------------------------------------------------ readers

def _p2p_sigma(f):
    """Per-point noise from the point-to-point scatter (robust; insensitive to slow trends)."""
    d = np.diff(f[np.isfinite(f)])
    return 1.4826 * np.median(np.abs(d - np.median(d))) / np.sqrt(2) if len(d) > 10 else np.nan


def read_k2(path, product, sector):
    """A K2 light curve in lc._read_one's format. K2SFF: the best-aperture flux corrected for the roll (FCOR),
    thruster-firing cadences (MOVING) removed. EVEREST 2.0: the pixel-level-decorrelated flux with the
    co-trending vectors applied (FCOR), Kepler quality flags. Neither has usable per-point errors: the error is
    the point-to-point scatter. Times BKJD -> BTJD. K2 has no centroids or background in these files."""
    from astropy.io import fits

    from .lc import KEPLER_BITMASK
    with fits.open(path, memmap=False) as h:
        d = h[1].data
        if product == "K2SFF":
            t, f, raw = (np.asarray(d[c], float) for c in ("T", "FCOR", "FRAW"))
            good = np.asarray(d["MOVING"]) == 0
        else:
            t, f, raw = (np.asarray(d[c], float) for c in ("TIME", "FCOR", "FRAW"))
            good = (np.asarray(d["QUALITY"], np.int64) & KEPLER_BITMASK) == 0
    ok = good & np.isfinite(t) & np.isfinite(f) & (f > 0)
    if ok.sum() < 100:
        return None
    t, f, raw = t[ok] + (BKJD0 - BTJD0), f[ok] / np.nanmedian(f[ok]), raw[ok] / np.nanmedian(raw[ok])
    # 5-sigma clipping of single high points (cosmic rays, asteroids); low points stay (transits)
    from scipy.ndimage import median_filter
    resid = f - median_filter(f, 5, mode="nearest")
    sig = _p2p_sigma(f)
    keep = resid < 5 * sig
    t, f, raw = t[keep], f[keep], raw[keep]
    n = len(t)
    nan = np.full(n, np.nan)
    return dict(time=t, flux=f, err=np.full(n, _p2p_sigma(f)), sector=np.full(n, sector), sap=raw,
                cadence_s=np.full(n, 1765.5), centr1=nan, centr2=nan.copy(), bkg=nan.copy(), dumps=np.array([]),
                crowdsap=np.nan)


# ------------------------------------------------------------------------------------------------ downloads

def _session():
    import requests
    ses = requests.Session()
    ses.headers["User-Agent"] = "exomoons-pipeline/0.1"
    return ses


def _get_file(ses, url, path, tries=4, min_bytes=1000):
    import time
    if path.exists() and path.stat().st_size >= min_bytes:
        return "ok", path.stat().st_size
    path.parent.mkdir(parents=True, exist_ok=True)
    for k in range(tries):
        try:
            r = ses.get(url, timeout=180)
            if r.status_code == 404:
                return "missing", 0
            r.raise_for_status()
            tmp = path.with_suffix(path.suffix + ".part")
            tmp.write_bytes(r.content)
            tmp.rename(path)
            return "ok", len(r.content)
        except Exception as e:  # noqa: BLE001 - network errors: retry, then record
            err = f"{type(e).__name__}"
            time.sleep(2 * (k + 1))
    return f"error:{err}", 0


K2SFF_SCRIPT = "https://archive.stsci.edu/hlsps/k2sff/download_scripts/hlsp_k2sff_k2_lightcurve_c{c:02d}_kepler_v1_bulk-dl-llc.sh"
K2SFF_RE = re.compile(r'"(https://mast\.stsci\.edu/api/v0\.1/Download/file/\?&uri=mast:HLSP/k2sff/[^"]*?'
                      r'hlsp_k2sff_k2_lightcurve_(\d{9})-c(\d+)_kepler_v1_llc\.fits)"')
# EVEREST 2.0 folders: campaigns 10 and 11 were split (only C10's second part is usable); no C9 or C19
EVEREST_PARTS = {10: ["102"], 11: ["111", "112"], 9: [], 19: []}
EVEREST_URL = ("https://mast.stsci.edu/api/v0.1/Download/file/?uri=mast:HLSP/everest/v2/c{part}/{hi:09d}/{lo:05d}/"
               "hlsp_everest_k2_llc_{epic}-c{part}_kepler_v2.0_lc.fits")


def k2sff_urls(campaigns, epics):
    """K2SFF light-curve URLs of the given stars, parsed from MAST's bulk-download scripts (never executed)."""
    ses = _session()
    d = DATA / "mast_scripts" / "k2sff"
    d.mkdir(parents=True, exist_ok=True)
    out = []
    for c in sorted(campaigns):
        f = d / f"hlsp_k2sff_k2_lightcurve_c{c:02d}_kepler_v1_bulk-dl-llc.sh"
        if not f.exists():
            _get_file(ses, K2SFF_SCRIPT.format(c=c), f)
        if not f.exists():
            continue
        for m in K2SFF_RE.finditer(f.read_text()):
            if int(m.group(2)) in epics:
                out.append((int(m.group(2)), c, m.group(3), "K2SFF", m.group(1)))
    return out


def fetch_k2(s, threads=6):
    import concurrent.futures as cf
    k = s[s.use_k2]
    want = {}
    for r in k.itertuples():
        for c in str(r.k2_campaigns).split(","):
            want.setdefault(int(c), set()).add(int(r.epic))
    jobs = []
    for c, ep in want.items():
        for e in ep:
            for part in EVEREST_PARTS.get(c, [f"{c:02d}"]):
                jobs.append((e, c, part, "EVEREST", EVEREST_URL.format(part=part, hi=e // 100000 * 100000,
                                                                       lo=e % 100000, epic=e)))
    jobs += k2sff_urls(want, {e for v in want.values() for e in v})
    ses = _session()

    def one(j):
        e, c, part, prod, url = j
        path = MDATA / "k2" / f"{e}" / url.split("/")[-1]
        st, nb = _get_file(ses, url, path)
        return dict(epic=e, campaign=c, part=part, product=prod, path=str(path.relative_to(DATA)), status=st,
                    bytes=nb)

    rows = []
    with cf.ThreadPoolExecutor(threads) as ex:
        for i, r in enumerate(ex.map(one, jobs), 1):
            rows.append(r)
            if i % 200 == 0:
                print(f"k2 {i}/{len(jobs)}", flush=True)
    man = pd.DataFrame(rows)
    man.to_csv(MDATA / "manifest_k2.csv", index=False)
    print(man.groupby(["product", "status"]).size())


CHEOPS_API = "https://cheops-webapp-pg.obsuksprd2.unige.ch/"
CHEOPS_COLS = {"obj_date_bjd_vect": "time", "photom_flux_vect": "flux", "photom_flux_vect_err": "err",
               "photom_roll_angle_vect": "roll", "photom_background_vect": "bkg", "photom_centroid_x_vect": "cx",
               "photom_centroid_y_vect": "cy", "photom_conta_lc_vect": "conta", "photom_event_vect": "event",
               "photom_event_cosmic_flag": "cosmic", "photom_event_saa_flag": "saa",
               "photom_event_earth_flag": "earth", "photom_event_moon_flag": "moon",
               "image_metadata_hk_temp_fee_ccd": "t_ccd", "photom_flux_raw_vect": "flux_raw"}


def fetch_cheops_visit(ses, target, file_key, aperture="default"):
    """One CHEOPS visit's DRP light curve from DACE (anonymous GET of the photometry endpoint), saved as .npz
    with times in BTJD."""
    import time
    path = MDATA / "cheops" / f"{file_key}_{aperture}.npz"
    if path.exists():
        return "ok", path
    path.parent.mkdir(parents=True, exist_ok=True)
    params = dict(aperture=aperture, filters=json.dumps({"file_key": {"equal": [file_key]}}), sort="{}")
    for k in range(4):
        try:
            r = ses.get(CHEOPS_API + f"photometry/{target}", params=params, timeout=180,
                        headers={"Accept": "application/json"})
            r.raise_for_status()
            cols = {}
            for c in r.json()["parameters"]:
                for key in c:
                    if key.endswith("Values") and c[key] and c["variableName"] in CHEOPS_COLS:
                        cols[CHEOPS_COLS[c["variableName"]]] = np.asarray(c[key], float)
            if "time" not in cols:
                return "empty", None
            cols["time"] = cols["time"] + 2400000.0 - BTJD0  # RJD -> BTJD
            np.savez_compressed(path, **cols)
            return "ok", path
        except Exception as e:  # noqa: BLE001
            err = type(e).__name__
            time.sleep(3 * (k + 1))
    return f"error:{err}", None


def fetch_cheops(s, threads=4):
    import concurrent.futures as cf
    v = load_cheops_visits().set_index("file_key")
    keys = sorted({k for x in s[s.use_cheops].cheops_visits.dropna() for k in x.split(";")})
    ses = _session()

    def one(fk):
        st, path = fetch_cheops_visit(ses, v.loc[fk, "obj_id_catname"], fk)
        return dict(file_key=fk, target=v.loc[fk, "obj_id_catname"], status=st,
                    path=str(path.relative_to(DATA)) if path else "")

    rows = []
    with cf.ThreadPoolExecutor(threads) as ex:
        for i, r in enumerate(ex.map(one, keys), 1):
            rows.append(r)
            if i % 100 == 0:
                print(f"cheops {i}/{len(keys)}", flush=True)
    man = pd.DataFrame(rows)
    man.to_csv(MDATA / "manifest_cheops.csv", index=False)
    print(man.status.value_counts())


def fetch_jwst(s, threads=4):
    """STScI pipeline white-light curves (stage-3 _whtlt.ecsv) of the public JWST TSOs holding a transit."""
    import concurrent.futures as cf
    from astroquery.mast import Observations
    j = load_jwst_obs().set_index("obs_id")
    ids = sorted({k for x in s[s.use_jwst].jwst_obs.dropna() for k in x.split(";")})
    ses = _session()

    def one(oid):
        try:
            prods = Observations.get_product_list(str(int(j.loc[oid, "obsid"]))).to_pandas()
        except Exception as e:  # noqa: BLE001
            return [dict(obs_id=oid, status=f"error:list:{type(e).__name__}")]
        w = prods[(prods.productSubGroupDescription == "WHTLT") & (prods.dataRights == "PUBLIC")]
        if w.empty:
            return [dict(obs_id=oid, status="no_whtlt")]
        out = []
        for r in w.itertuples():
            url = "https://mast.stsci.edu/api/v0.1/Download/file/?uri=" + r.dataURI
            path = MDATA / "jwst" / r.productFilename
            st, nb = _get_file(ses, url, path, min_bytes=100)
            out.append(dict(obs_id=oid, file=r.productFilename, path=str(path.relative_to(DATA)), status=st,
                            bytes=nb))
        return out

    rows = []
    with cf.ThreadPoolExecutor(threads) as ex:
        for i, r in enumerate(ex.map(one, ids), 1):
            rows += r
            if i % 50 == 0:
                print(f"jwst {i}/{len(ids)}", flush=True)
    man = pd.DataFrame(rows)
    man.to_csv(MDATA / "manifest_jwst.csv", index=False)
    print(man.status.value_counts())


EXOCLOCK_PAGE = "https://www.exoclock.space/database/planets/{name}/"
_ROW_RE = re.compile(r"<br>(\d{4}-\d{2}-\d{2})</td>(.*?)</tr>", re.S)
_OC_RE = re.compile(r">\s*(-?[\d.]+)\s*&plusmn;\s*([\d.]+)\s*<")
_HREF_RE = re.compile(r'href="(/database/(?:observations|etd|literature|space)/[^"]+)"')


def parse_exoclock(html):
    """O-C rows of an ExoClock planet page: date, O-C and error [min], kind (observations = ExoClock network,
    etd = Exoplanet Transit Database, literature, space), the link, and the free-text columns."""
    rows = []
    for m in _ROW_RE.finditer(html):
        body = m.group(2)
        oc = _OC_RE.search(body)
        href = _HREF_RE.search(body)
        if not oc or not href:
            continue
        kind = href.group(1).split("/")[2]
        # observer names and e-mail addresses (in the page text and links) are not kept
        filt = re.search(r"/\s*([A-Za-z0-9\'\-]{1,12})\s*/\s*[\d.]+\s*<", body)
        rows.append(dict(date=m.group(1), oc_min=float(oc.group(1)), oc_err_min=float(oc.group(2)), kind=kind,
                         filter=filt.group(1) if filt else ""))
    return rows


def fetch_exoclock(s, delay_s=1.0):
    import time
    names = sorted(set(s[s.n_exoclock > 0].exoclock_name.dropna()))
    ses = _session()
    d = MDATA / "exoclock"
    d.mkdir(parents=True, exist_ok=True)
    for i, n in enumerate(names, 1):
        f = d / f"{n}.html"
        if not f.exists():
            st, _ = _get_file(ses, EXOCLOCK_PAGE.format(name=n), f, min_bytes=100)
            time.sleep(delay_s)
        if i % 50 == 0:
            print(f"exoclock {i}/{len(names)}", flush=True)
    exoclock_table(names)


def exoclock_table(names=None):
    """Mid-transit times from the saved ExoClock pages: T = T0 + E P + O-C with ExoClock's current ephemeris."""
    d = MDATA / "exoclock"
    if names is None:
        names = sorted(f.stem for f in d.glob("*.html"))
    ex = json.load(open(CATALOGS / "multi_exoclock_planets.json"))
    rows = []
    for n in names:
        f = d / f"{n}.html"
        if not f.exists():
            continue
        e = ex[n]
        for r in parse_exoclock(f.read_text(errors="replace")):
            rows.append(dict(exoclock_name=n, T0_bjd=e["ephem_mid_time"], P=e["ephem_period"], **r))
    t = pd.DataFrame(rows)
    # epoch from the observing date (the night starting on that date) and the ephemeris the O-C refers to
    jd = pd.to_datetime(t.date).map(lambda x: x.to_julian_date()).values + 0.5
    t["epoch"] = np.round((jd - t.T0_bjd) / t.P).astype(int)
    t["tc_btjd"] = t.T0_bjd + t.epoch * t.P + t.oc_min / 1440 - BTJD0
    t.to_csv(OUT / "exoclock_times.csv", index=False)
    print(t.groupby("kind").size())


def fetch_kepler(s, threads=8):
    """Kepler long-cadence light curves of sample planets whose stars the Kepler run did not download."""
    import concurrent.futures as cf

    from . import kepler as kep
    need = sorted({int(x) for x in s[(s.n_kepler == -1) & s.use_kepler].kic.dropna()})
    print(f"kepler: {len(need)} stars to fetch", flush=True)
    rows = []
    # kepler.fetch_star saves into data/raw_kepler/<kic>/ like the Kepler run; the manifest of these extra stars
    # is kept apart (kepler.download would rewrite the Kepler run's own manifest)
    with cf.ThreadPoolExecutor(threads) as ex:
        for i, r in enumerate(ex.map(kep.fetch_star, need), 1):
            rows += r
            if i % 20 == 0:
                print(f"kepler {i}/{len(need)}", flush=True)
    man = pd.DataFrame(rows)
    man.to_csv(MDATA / "manifest_kepler_extra.csv", index=False)
    print(man.status.value_counts())


if __name__ == "__main__":
    stage = sys.argv[1] if len(sys.argv) > 1 else ""
    if stage == "census":
        census()
    elif stage == "sample":
        sample()
    elif stage == "fetch":
        smp = pd.read_csv(OUT / "sample.csv")
        {"k2": fetch_k2, "cheops": fetch_cheops, "jwst": fetch_jwst, "exoclock": fetch_exoclock,
         "kepler": fetch_kepler}[sys.argv[2]](smp)
    elif stage == "exoclock_table":
        exoclock_table()
    else:
        print(__doc__)
