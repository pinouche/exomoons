"""CoRoT long-run data for the exomoon search (run with EXOMOONS_RUN=corot).

fetch     catalogs: Deleuil et al. (2018, A&A 619, A97; VizieR J/A+A/619/A97) table A.2, the planetary candidates
          of the whole CoRoT/Exo mission with their status after follow-up, and TIC v8 stellar parameters (MAST)
          for their hosts. Saved in data/catalogs/ (untrusted input, parsed as text).
catalog   planets: the candidates whose status is planet (P), unresolved (unr) or "wide CCF" (WCCF: follow-up could
          not measure radial velocities, the nature stays open) and that were observed in a long run; eclipsing
          binaries (CEB, PEB) and spectroscopic binaries (SB) are left out, as KOI false positives are. Confirmed
          planets take their names and parameters from the NASA Exoplanet Archive. Star ids in the 'tic' columns
          are CoRoT ids; times are in the pipeline's BTJD frame (negative for CoRoT); the 'sector' column holds the
          run number (RUNS, chronological).
list      every long-run light curve of the catalog's stars, from the NASA Exoplanet Archive's ETSS query service
          (one query per star; result pages parsed as text). It serves LRa01-LRa06 and LRc01-LRc08 (its query form
          lists LRc09 but returns no light curves for it; LRc10 and LRa07 are not there): 17 objects have no data.
download  the N2 FITS light curves (resumable) and the run's manifest.

The N2 light curves are aperture photometry without a systematics correction (no PDC equivalent, no centroids, no
momentum dumps). read_n2 keeps cadences with STATUS == 0 (SAA crossings, hot-pixel and other events flagged), bins
the 32-s oversampled cadences to CoRoT's standard 512 s (16 exposures per bin, at least 8 needed), and takes the
flux error from the light curve's point-to-point scatter (the N2 files carry no per-point errors). Chromatic files
(CHR) are used through their white flux (the sum of the three colours).
"""
import concurrent.futures as cf
import os
import re
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

from . import catalog, lc as lcmod
from .config import BTJD0, CATALOGS, DATA, MANIFEST, RESULTS

RAW_COROT = DATA / "raw_corot"   # downloaded CoRoT light curves (untrusted input), one folder per run
COROT_JD0 = 2451545.0             # CoRoT Julian day 0 (DATEHEL = HJD - 2451545)
# all CoRoT/Exo runs in time order; the pipeline's 'sector' is the place in this list (1 = IRa01)
RUNS = ["IRa01", "SRc01", "LRc01", "LRa01", "SRa01", "LRc02", "SRc02", "SRa02", "LRa02", "LRc03", "LRc04", "LRa03",
        "SRa03", "LRc05", "LRc06", "LRa04", "LRa05", "LRc07", "SRc03", "LRc08", "SRa04", "SRa05", "LRa06", "LRc09",
        "LRc10", "LRa07"]
RUN_NUM = {r: i + 1 for i, r in enumerate(RUNS)}
LONG_RUNS = [r for r in RUNS if r.startswith("LR")]
ARCHIVE_RUNS = [r for r in LONG_RUNS if r not in ("LRc10", "LRa07")]  # long runs the NASA archive holds
KEEP_NATURE = {"P", "unr", "WCCF"}
CADENCE_S = 512.0

VIZIER = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/A%2BA/619/A97/{t}&-out.all&-out.max=unlimited"
ETSS = ("https://exoplanetarchive.ipac.caltech.edu/cgi-bin/bgTools/nph-bgExec?bgApp=/ETSS/nph-etss"
        "&etss_dataset=corot_exo&etssdetail={cid}&etssfind=View")
FITS_URL = "https://exoplanetarchive.ipac.caltech.edu/data/ETSS/corot_exo/FITSfiles/{run}/{name}.fits"
ROW_RE = re.compile(r"lightcurve/(\w+?)/+(EN2_STAR_(CHR|MON)_(\d{10})_\w+?)_lc\.tbl")
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "exomoons-pipeline/0.1"
R_JUP_RE = 11.209


def _get(url, **kw):
    for attempt in range(6):
        try:
            r = SESSION.get(url, timeout=300, **kw)
            if r.status_code == 404:
                return None
            r.raise_for_status()
            return r
        except requests.RequestException:
            if attempt == 5:
                raise
            time.sleep(5 * (attempt + 1))


# ------------------------------------------------------------------------------------------ catalogs

def _read_vizier_tsv(path):
    lines = [ln.rstrip("\n") for ln in open(path) if not ln.startswith("#") and ln.strip()]
    hdr = lines[0].split("\t")
    rows = [ln.split("\t") for ln in lines[3:]]   # header, units, dashes
    d = pd.DataFrame(rows, columns=hdr).apply(lambda s: s.str.strip())
    for c in d.columns:
        if c not in ("Run", "SpType", "Nature", "FU"):
            d[c] = pd.to_numeric(d[c], errors="coerce")
    return d.rename(columns={"Rp/R*": "k", "e_Rp/R*": "e_k", "a/R*": "aR", "e_a/R*": "e_aR", "rho*": "rho",
                             "e_rho*": "e_rho", "_RA": "ra", "_DE": "dec"})


def fetch_catalogs():
    """Deleuil et al. (2018) table A.2 and TIC parameters for its stars (nearest TIC source within 4 arcsec whose
    Gaia G is within 1.5 mag of the CoRoT r magnitude)."""
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    from astroquery.mast import Catalogs
    CATALOGS.mkdir(parents=True, exist_ok=True)
    out = CATALOGS / "corot_deleuil2018_tablea2.tsv"
    if not out.exists():
        r = _get(VIZIER.format(t="tablea2"))
        out.write_bytes(r.content)
    d = _read_vizier_tsv(out)
    tic_out = CATALOGS / "corot_tic.csv"
    have = pd.read_csv(tic_out) if tic_out.exists() else pd.DataFrame(columns=["corot"])
    rows = have.to_dict("records")
    todo = d[d.Nature.isin(KEEP_NATURE) & d.Run.map(lambda s: any(r in LONG_RUNS for r in _runs(s)))]
    todo = todo.drop_duplicates("CoRoT")
    todo = todo[~todo.CoRoT.isin(set(have.corot))]
    for i, r in enumerate(todo.itertuples(), 1):
        try:
            t = Catalogs.query_region(SkyCoord(r.ra, r.dec, unit="deg"), radius=4 * u.arcsec, catalog="TIC")
        except Exception as e:  # noqa: BLE001
            print(f"TIC query failed for {r.CoRoT}: {e}", flush=True)
            continue
        t = t.to_pandas() if len(t) else pd.DataFrame()
        rec = dict(corot=int(r.CoRoT), n_tic=len(t))
        if len(t):
            t["dg"] = (t.GAIAmag - r.rmag).abs()
            ok = t[(t.dg < 1.5) | t.GAIAmag.isna()].sort_values("dstArcSec")
            if len(ok):
                b = ok.iloc[0]
                rec.update(tic_id=int(b.ID), tic_sep=float(b.dstArcSec), gmag=b.GAIAmag, tic_tmag=b.Tmag,
                           tic_teff=b.Teff, tic_rad=b.rad, tic_mass=b["mass"], tic_logg=b.logg,
                           tic_lumclass=b.lumclass, tic_contratio=b.contratio)
        rows.append(rec)
        if i % 25 == 0:
            pd.DataFrame(rows).to_csv(tic_out, index=False)
            print(f"TIC {i}/{len(todo)}", flush=True)
    pd.DataFrame(rows).to_csv(tic_out, index=False)
    print(f"Deleuil table A.2: {len(d)} rows; TIC matches: {pd.DataFrame(rows).tic_id.notna().sum()}", flush=True)


# Main-sequence parameters by spectral type (Pecaut & Mamajek 2013, version 2019): Teff, R, M. Used only where the
# TIC has nothing for a star.
_MS = {"F0": (7220, 1.73, 1.61), "F5": (6510, 1.36, 1.33), "G0": (5920, 1.10, 1.08), "G5": (5660, 0.93, 0.98),
       "K0": (5280, 0.86, 0.88), "K5": (4440, 0.70, 0.73), "M0": (3850, 0.59, 0.57), "A5": (8100, 1.70, 1.86)}


def _from_sptype(sp):
    if not isinstance(sp, str) or len(sp) < 2 or sp[0] not in "AFGKM":
        return (np.nan, np.nan, np.nan)
    sub = float(sp[1]) if sp[1].isdigit() else 0.0
    keys = [k for k in _MS if k[0] == sp[0]]
    k = min(keys, key=lambda k: abs(float(k[1]) - sub))
    return _MS[k]


def _runs(s):
    return [r for r in str(s).split() if r in RUN_NUM]


def load_candidates():
    d = _read_vizier_tsv(CATALOGS / "corot_deleuil2018_tablea2.tsv")
    tic = pd.read_csv(CATALOGS / "corot_tic.csv").set_index("corot")
    d = d[d.Nature.isin(KEEP_NATURE)].copy()
    d["runs"] = d.Run.map(lambda s: " ".join(_runs(s)))
    d["lr"] = d.Run.map(lambda s: [r for r in _runs(s) if r in LONG_RUNS])
    d = d[d.lr.map(len) > 0].copy()
    d["n_cand"] = d.groupby("CoRoT").CoRoT.transform("count")
    d = d.sort_values(["CoRoT", "Per"])
    d["num"] = d.groupby("CoRoT").cumcount() + 1
    rows = []
    for r in d.itertuples():
        tr_ = tic.loc[r.CoRoT] if r.CoRoT in tic.index else None
        teff, rs, ms = _from_sptype(r.SpType)
        src = "SpType"
        if tr_ is not None and np.isfinite(tr_.get("tic_rad", np.nan)) and tr_.tic_rad > 0:
            teff = tr_.tic_teff if np.isfinite(tr_.tic_teff) else teff
            rs = tr_.tic_rad
            ms = tr_.tic_mass if np.isfinite(tr_.tic_mass) and tr_.tic_mass > 0 else np.nan
            src = "TIC"
        kr = r.k if np.isfinite(r.k) and 0 < r.k < 1 else np.sqrt(max(r.Depth, 0) / 100)
        rows.append(dict(
            pid=f"CoRoT-ID {r.CoRoT}" + (f".{r.num:02d}" if r.n_cand > 1 else ""), tic=int(r.CoRoT), toi=np.nan,
            pl_name="", disp={"P": "PLANET", "unr": "CANDIDATE (unresolved)", "WCCF": "CANDIDATE (wide CCF)"}[r.Nature],
            period=r.Per, period_err=r.e_Per, t0=r.Epoch - BTJD0, t0_err=r.e_Epoch, dur_hr=r.Dur,
            depth_ppm=r.Depth * 1e4, rp_re=kr * rs * 109.2 if np.isfinite(rs) else np.nan, mp_me=np.nan,
            rs=rs, ms=ms, teff=teff, logg=np.nan, tmag=r.rmag, ra=r.ra, dec=r.dec, toi_sectors=r.runs,
            controversial=0, teq=np.nan, insol=np.nan, koi_snr=np.nan, mp_source="", source="Deleuil2018",
            nature=r.Nature, star_source=src, deleuil_flag=r.Flag, deleuil_sptype=r.SpType,
            deleuil_rho=r.rho, contfact=np.nan))
    return pd.DataFrame(rows)


def attach_confirmed(cand):
    """Names and parameters of the confirmed planets (NASA Exoplanet Archive, position within 5 arcsec and period
    within 1 %); confirmed transiting planets of the same stars that table A.2 lacks are added."""
    n = pd.read_csv(CATALOGS / "nea_pscomppars_transiting.csv", low_memory=False)
    n = n[n.pl_name.str.startswith("CoRoT")].copy()
    cand = cand.copy()
    extra = []
    for r in n.itertuples():
        d = np.hypot((cand.ra - r.ra) * np.cos(np.radians(r.dec)), cand.dec - r.dec) * 3600
        near = cand[d < 5]
        if near.empty:
            continue
        same = near[np.abs(near.period / r.pl_orbper - 1) < 0.01]
        mp = r.pl_bmasse if np.isfinite(r.pl_bmasse) else np.nan
        upd = dict(pl_name=r.pl_name, disp="CONFIRMED", rp_re=r.pl_rade, mp_me=mp, rs=r.st_rad, ms=r.st_mass,
                   teff=r.st_teff, logg=r.st_logg, star_source="NEA",
                   mp_source="catalog(NEA)" if np.isfinite(mp) else "",
                   controversial=int(r.pl_controv_flag) if np.isfinite(r.pl_controv_flag) else 0)
        if np.isfinite(r.pl_trandur):
            upd["dur_hr"] = r.pl_trandur
        if np.isfinite(r.pl_trandep):
            upd["depth_ppm"] = r.pl_trandep * 1e4
        if len(same):
            i = same.index[0]
            for k_, v in upd.items():
                if not (isinstance(v, float) and not np.isfinite(v)):
                    cand.at[i, k_] = v
            cand.at[i, "pid"] = r.pl_name
            cand.at[i, "source"] = "Deleuil2018+NEA"
        else:
            base = near.iloc[0].to_dict()
            base.update(upd, pid=r.pl_name, period=r.pl_orbper, period_err=r.pl_orbpererr1,
                        t0=r.pl_tranmid - BTJD0, t0_err=r.pl_tranmiderr1, source="NEA", nature="P")
            extra.append(base)
            print(f"added {r.pl_name} (not in table A.2) to CoRoT {base['tic']}", flush=True)
    return pd.concat([cand, pd.DataFrame(extra)], ignore_index=True) if extra else cand


def build_catalog():
    RESULTS.mkdir(parents=True, exist_ok=True)
    p = attach_confirmed(load_candidates())
    p = catalog.fill_physical(p)
    # predicted-time errors at the star's own long run(s), not at one mid-mission date (catalog._ephem_sigma)
    files = DATA / "corot_files.csv"
    mid = {}
    if files.exists():
        f = pd.read_csv(files)
        mid = f.groupby("tic").t_mid.median().to_dict()
    t_mid = p.tic.map(mid).fillna(p.t0)
    t0e = np.where(np.isfinite(p.t0_err) & (p.t0_err > 0), p.t0_err, 0.01)
    pe = np.where(np.isfinite(p.period_err) & (p.period_err > 0), p.period_err, 1e-4 * p.period)
    p["sigma_t_pred_hr"] = 24 * np.hypot(t0e, np.round((t_mid - p.t0) / p.period) * pe)
    p["benchmark"] = ""
    p = p.sort_values(["tic", "period"]).reset_index(drop=True)
    p.to_csv(RESULTS / "planets.csv", index=False)
    stars = p.groupby("tic").agg(
        tmag=("tmag", "first"), n_planets=("pid", "count"), ra=("ra", "first"), dec=("dec", "first"),
        ecl_lat=("ecl_lat", "first"), pids=("pid", lambda s: ";".join(s)), runs=("toi_sectors", "first")).reset_index()
    stars.to_csv(RESULTS / "targets.csv", index=False)
    print(f"objects: {len(p)} on {len(stars)} stars; {p.disp.value_counts().to_dict()}", flush=True)
    return p


# ------------------------------------------------------------------------------------------ file list, download

def list_star(cid):
    """Long-run light curves of one CoRoT star: [(run, file stem, CHR|MON)]."""
    r = _get(ETSS.format(cid=int(cid)))
    if r is None:
        return []
    out = sorted({(m.group(1), m.group(2), m.group(3)) for m in ROW_RE.finditer(r.text)
                  if int(m.group(4)) == int(cid)})
    return [x for x in out if x[0] in LONG_RUNS]


def list_files(cids, workers=4):
    rows = []
    with cf.ThreadPoolExecutor(workers) as ex:
        for cid, res in zip(cids, ex.map(list_star, cids)):
            if not res:
                rows.append(dict(tic=int(cid), run="", name="", kind="", url=""))
            for run, name, kind in res:
                rows.append(dict(tic=int(cid), run=run, name=name, kind=kind, url=FITS_URL.format(run=run, name=name)))
    f = pd.DataFrame(rows)
    # mid-time of each file from its name (start and end dates, UT): for the ephemeris-error estimate
    def mid(name):
        m = re.search(r"_(\d{8}T\d{6})_(\d{8}T\d{6})$", name or "")
        if not m:
            return np.nan
        a, b = (pd.Timestamp(x) for x in m.groups())
        return (a + (b - a) / 2).value / 86400e9 + 2440587.5 - BTJD0  # ns since 1970 -> JD
    f["t_mid"] = f.name.map(mid)
    f.to_csv(DATA / "corot_files.csv", index=False)
    print(f"{(f.name != '').sum()} long-run files for {f[f.name != ''].tic.nunique()} of {len(cids)} stars", flush=True)
    return f


def fetch_file(row):
    d = RAW_COROT / row["run"]
    d.mkdir(parents=True, exist_ok=True)
    path = d / (row["name"] + ".fits")
    status = "ok"
    if not lcmod.file_ok(path):
        tmp = path.with_name(path.name + ".part")
        try:
            r = _get(row["url"], stream=True)
            with open(tmp, "wb") as fh:
                for chunk in r.iter_content(1 << 20):
                    fh.write(chunk)
            tmp.rename(path)
        except (requests.RequestException, OSError, AttributeError) as e:
            status = f"error: {type(e).__name__}"
    if status == "ok" and not lcmod.file_ok(path):
        status = "incomplete"
    return dict(tic=int(row["tic"]), sector=RUN_NUM[row["run"]], product=f"COROT-{row['kind']}",
                filename=path.name, url=row["url"], path=str(path.relative_to(DATA)), status=status,
                bytes=path.stat().st_size if path.exists() else 0, run=row["run"])


def download(workers=4):
    f = pd.read_csv(DATA / "corot_files.csv")
    f = f[f.name.notna() & (f.name != "")]
    t0, rows = time.time(), []
    with cf.ThreadPoolExecutor(workers) as ex:
        for i, res in enumerate(ex.map(fetch_file, f.to_dict("records")), 1):
            rows.append(res)
            if i % 25 == 0 or i == len(f):
                gb = sum(r["bytes"] for r in rows) / 1e9
                print(f"{i}/{len(f)} files, {gb:.2f} GB, {(time.time() - t0) / 60:.1f} min", flush=True)
    man = pd.DataFrame(rows)
    bad = man[man.status != "ok"]
    man[man.status == "ok"].to_csv(MANIFEST, index=False)
    print(f"manifest: {int((man.status == 'ok').sum())} files for {man[man.status == 'ok'].tic.nunique()} stars; "
          f"{len(bad)} failed", flush=True)
    return man


# ------------------------------------------------------------------------------------------ light curves

def _bin_512(t, cols, short):
    """Bin the 32-s cadences (short) into 512-s bins (at least 8 good exposures); other cadences stay."""
    ts = t[short]
    if not len(ts):
        return t, cols
    k = np.floor((ts - ts[0]) * 86400 / CADENCE_S + 1e-6).astype(np.int64)
    u, inv, cnt = np.unique(k, return_inverse=True, return_counts=True)
    keep = cnt >= 8
    tb = np.bincount(inv, weights=ts)[keep] / cnt[keep]
    out = {}
    for name, v in cols.items():
        vs = v[short]
        good = np.isfinite(vs)
        s = np.bincount(inv, weights=np.where(good, vs, 0.0))
        n = np.bincount(inv, weights=good.astype(float))
        out[name] = np.concatenate([v[~short], (s / np.where(n > 0, n, np.nan))[keep]])
    tt = np.concatenate([t[~short], tb])
    o = np.argsort(tt)
    return tt[o], {k_: v[o] for k_, v in out.items()}


# Jumps: a hot pixel in the aperture (cosmic-ray damage) adds flux from one cadence to the next, for hours ("telegraphic"
# plateaus), until the end of the run, or decaying over hours to days. Kepler's PDC corrects such sudden sensitivity
# changes; the N2 light curves do not, and a constant offset cannot correct the decaying ones (tried: it made the
# light curves worse). A jump is instead cut out: the data within JUMP_CUT_D of it are dropped, which leaves a gap
# longer than the 0.5-d break tolerance of the pipeline's and Pandora's detrending (wotan), so each side is detrended
# on its own and nothing is invented. A jump is a change of the 34-min median level (JUMP_K binned cadences on each
# side) above JUMP_SIGMA times its robust scatter, the largest within +-JUMP_K cadences, that still holds (same
# sign, at least half the size) between the medians over JUMP_HOLD_H on each side. The known transits of every
# catalog object of the star are masked, and a level change is never measured across a masked transit or a gap
# longer than 0.5 d (the detrending splits there anyway), so a transit, a star's variability across a transit, or
# a moon dip (far below the threshold) cannot be taken for a jump.
JUMP_K = 4
JUMP_SIGMA = 5.0
JUMP_HOLD_H = 1.0
JUMP_CUT_D = 0.26
_CACHE = {}


def transit_mask(cid, t):
    """Known transits of the star's catalog objects (catalog ephemeris), with a margin of 1 h and twice the
    predicted-time error beyond 0.75 T14."""
    from .transit import phase
    if "planets" not in _CACHE:
        f = RESULTS / "planets.csv"
        _CACHE["planets"] = pd.read_csv(f) if f.exists() else pd.DataFrame(columns=["tic"])
    p = _CACHE["planets"]
    m = np.zeros(len(t), bool)
    for r in p[p.tic == int(cid)].itertuples():
        dur = r.dur_hr / 24 if np.isfinite(r.dur_hr) and r.dur_hr > 0 else 0.2
        sp = min(r.sigma_t_pred_hr / 24, 1.0) if np.isfinite(r.sigma_t_pred_hr) else 0.1
        hw = 0.75 * dur + 2 * sp + 1 / 24
        if hw < 0.25 * r.period:
            m |= np.abs(phase(t, r.t0, r.period)) < hw
    return m


def find_jumps(t, f, mask):
    """[(time of the jump, size)] in the unmasked points (see JUMP_K)."""
    from numpy.lib.stride_tricks import sliding_window_view
    u = np.flatnonzero(~mask & np.isfinite(f))
    y, tu, K = f[u], t[u], JUMP_K
    if len(y) < 6 * K:
        return []
    med = np.median(sliding_window_view(y, K), axis=1)   # med[i] = median(y[i:i + K])
    j = np.arange(K, len(y) - K + 1)                       # boundary between y[j - 1] and y[j]
    s = med[j] - med[j - K]
    # boundaries that span a masked transit or a gap the detrending splits at anyway measure nothing
    ok = (u[j] - u[j - 1] == 1) & (tu[j] - tu[j - 1] < 0.5)
    sig = 1.4826 * np.median(np.abs(s[ok] - np.median(s[ok]))) if ok.any() else np.nan
    if not sig > 0:
        return []
    out, last = [], -10 * K
    for c in np.flatnonzero(ok & (np.abs(s) > JUMP_SIGMA * sig)):
        lo, hi = max(0, c - K), min(len(s), c + K + 1)
        if np.abs(s[c]) < np.abs(np.where(ok[lo:hi], s[lo:hi], 0)).max() or c - last <= K:
            continue
        jb = j[c]
        H = JUMP_HOLD_H / 24
        left = y[(tu >= tu[jb - 1] - H) & (tu <= tu[jb - 1])]
        right = y[(tu >= tu[jb]) & (tu <= tu[jb] + H)]
        if len(left) < K or len(right) < K:
            continue
        d = np.median(right) - np.median(left)
        if np.sign(d) != np.sign(s[c]) or abs(d) < 0.5 * abs(s[c]):
            continue
        out.append((0.5 * (tu[jb - 1] + tu[jb]), float(s[c])))
        last = c
    return out


def cut_jumps(t, f, mask):
    """Cadences to keep (False within JUMP_CUT_D of a jump), and the jumps."""
    js = find_jumps(t, f, mask)
    keep = np.ones(len(t), bool)
    for tj, _ in js:
        keep &= np.abs(t - tj) > JUMP_CUT_D
    return keep, js


def read_n2(path, sector, colours=False, jumps=True):
    """One N2 light curve as lc._read_one returns it: STATUS == 0 cadences, 32-s cadences binned to 512 s, white
    flux normalised by its median, data next to jumps cut out (cut_jumps), a constant error from the
    point-to-point scatter. colours=True: also the binned red, green and blue fluxes (CHR files), each
    normalised."""
    with fits.open(path, memmap=False) as h:
        hdr, d = h[0].header, h[1].data
        cid = int(hdr.get("COROTID", -1))
        names = d.names
        t = np.asarray(d["DATEHEL"], float) + COROT_JD0 - BTJD0
        st = np.asarray(d["STATUS"], np.int64)
        f = np.asarray(d["WHITEFLUX"], float)
        cols = {"flux": f, "bkg": np.asarray(d["BG"], float) if "BG" in names else np.full(len(t), np.nan)}
        if colours:
            for c in ("RED", "GREEN", "BLUE"):
                cols[c.lower()] = np.asarray(d[c + "FLUX"], float) if c + "FLUX" in names else np.full(len(t), np.nan)
        cont = hdr.get("CONTFACT", np.nan)
    ok = (st == 0) & np.isfinite(t) & np.isfinite(f) & (f > 0)
    t = t[ok]
    cols = {k: v[ok] for k, v in cols.items()}
    if len(t) < 200:
        return None
    o = np.argsort(t)
    t, cols = t[o], {k: v[o] for k, v in cols.items()}
    dt = np.diff(t) * 86400
    loc = np.minimum(np.r_[np.inf, dt], np.r_[dt, np.inf])   # each cadence's spacing to its nearest neighbour
    t, cols = _bin_512(t, cols, loc < 100)
    f = cols["flux"]
    good = np.isfinite(f) & (f > 0)
    t, cols = t[good], {k: v[good] for k, v in cols.items()}
    if len(t) < 100:
        return None
    med = np.nanmedian(cols["flux"])
    flux = cols["flux"] / med
    jl = []
    if jumps and os.environ.get("EXOMOONS_COROT_JUMPS", "1") != "0":   # =0: no cuts (comparison runs only)
        keep, jl = cut_jumps(t, flux, transit_mask(cid, t))
        t, flux, cols = t[keep], flux[keep], {k: v[keep] for k, v in cols.items()}
        if len(t) < 100:
            return None
    dd = np.diff(flux)
    sig = 1.4826 * np.median(np.abs(dd - np.median(dd))) / np.sqrt(2)
    n = len(t)
    out = dict(time=t, flux=flux, err=np.full(n, sig), sector=np.full(n, sector), sap=np.full(n, np.nan),
               cadence_s=np.full(n, CADENCE_S), centr1=np.full(n, np.nan), centr2=np.full(n, np.nan),
               bkg=cols["bkg"] / med, dumps=np.array([]),
               time_reference="DATEHEL rebased, exposure convention unverified",
               mixed_cadence=bool((loc < 100).any() and (loc >= 100).any()),
               crowdsap=1.0 - cont if np.isfinite(cont) and 0 <= cont < 1 else np.nan, jumps=jl)
    if colours:
        for c in ("red", "green", "blue"):
            v = cols[c]
            m = np.nanmedian(v) if np.isfinite(v).any() else np.nan
            out[c] = v / m if np.isfinite(m) and m > 0 else np.full(n, np.nan)
    return out


def main(args):
    cmd = args[0] if args else "catalog"
    if cmd == "fetch":
        fetch_catalogs()
    elif cmd == "list":
        cids = load_candidates().tic.unique()
        list_files(cids, workers=int(args[1]) if len(args) > 1 else 4)
    elif cmd == "catalog":
        build_catalog()
    elif cmd == "download":
        download(workers=int(args[1]) if len(args) > 1 else 4)


if __name__ == "__main__":
    main(sys.argv[1:])
