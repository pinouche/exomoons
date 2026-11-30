"""Kepler prime-mission data for the exomoon search (run with EXOMOONS_RUN=kepler).

catalog   planets: Kepler Objects of Interest (CONFIRMED and CANDIDATE, NASA Exoplanet Archive cumulative
          table) plus confirmed Kepler planets that are not KOIs (e.g. Kepler-1708 b, Kepler-150 f). Star ids
          (the 'tic' column everywhere) are KIC numbers; times are in the pipeline's BTJD frame.
samples   giants: the "cool giant" selection of Kipping et al. (2022, Nat. Astron. 6, 367): radius 0.5-2 Jupiter
          radii and (insolation < 1 Earth's, or Teq < 300 K, or P > 400 d), plus benchmark systems.
          p10: every KOI or confirmed planet with P >= 10 d (moons of closer planets rarely survive).
download  long-cadence PDCSAP light curves (Q0-Q17) of the chosen stars, listed from MAST's per-star directories
          (HTML index parsed as text). Resumable; the manifest takes each file's quarter from its FITS header.
"""
import concurrent.futures as cf
import re
import sys
import time

import numpy as np
import pandas as pd
import requests
from astropy.io import fits

from . import catalog, lc as lcmod
from .config import BKJD0, BTJD0, CATALOGS, DATA, MANIFEST, RAW_KEPLER, RESULTS

KEPLER_DIR = "https://archive.stsci.edu/missions/kepler/lightcurves/{p}/{k}/"
FILE_RE = re.compile(r'href="(kplr(\d{9})-(\d{13})_llc\.fits)"')
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "exomoons-pipeline/0.1"
R_JUP_RE = 11.209
# confirmed Kepler planets that are not in the KOI table and enter the samples
EXTRA = ["Kepler-1708 b", "Kepler-1654 b", "KIC 3558849 b", "Kepler-150 f"]
# epochs missing from the archive, measured from the light curve [BKJD, error d]: Kepler-1708 b's two transits
# fall at BKJD 772.2 (Q8) and 1509.3 (Q16) with the published period of 737.1131 d
MEASURED_T0 = {"Kepler-1708 b": (772.19, 0.02)}
# circumbinary planets: their transits are not periodic, so the pipeline's ephemeris model does not apply
CIRCUMBINARY = {"Kepler-16 b", "Kepler-34 b", "Kepler-453 b", "Kepler-1647 b"}
# systems with published exomoon claims or exomoon-like signals, analysed whatever the sample cuts say
BENCHMARKS = {"Kepler-1625 b": "Teachey & Kipping 2018; Heller & Hippke 2024",
              "Kepler-1708 b": "Kipping et al. 2022; Heller & Hippke 2024",
              "Kepler-1513 b": "Kipping & Yahalomi 2023 (TTVs from a planet, Yahalomi et al. 2024)",
              "Kepler-150 f": "Kipping et al. 2022 (rejected: starspots)"}


def load_koi():
    k = pd.read_csv(CATALOGS / "kepler_koi_cumulative.csv")
    k = k[k.koi_disposition.isin(["CONFIRMED", "CANDIDATE"]) & (k.koi_period > 0) & k.koi_time0bk.notna()]
    num = k.kepoi_name.str.extract(r"K0*(\d+)\.(\d+)")
    out = pd.DataFrame({
        "pid": "KOI-" + num[0] + "." + num[1],
        "tic": k.kepid.astype(np.int64),
        "toi": np.nan,
        "pl_name": k.kepler_name.fillna(""),
        "disp": k.koi_disposition,
        "period": k.koi_period,
        "period_err": k.koi_period_err1,
        "t0": k.koi_time0bk + BKJD0 - BTJD0,
        "t0_err": k.koi_time0bk_err1,
        "dur_hr": k.koi_duration,
        "depth_ppm": k.koi_depth,
        "rp_re": k.koi_prad,
        "mp_me": np.nan,
        "rs": k.koi_srad,
        "ms": k.koi_smass,
        "teff": k.koi_steff,
        "logg": k.koi_slogg,
        "tmag": k.koi_kepmag,
        "ra": k.ra,
        "dec": k.dec,
        "toi_sectors": "",
        "controversial": 0,
        "teq": k.koi_teq,
        "insol": k.koi_insol,
        "koi_snr": k.koi_model_snr,
    })
    out["mp_source"] = ""
    out["source"] = "KOI"
    return out.reset_index(drop=True)


def load_extra(koi):
    """Confirmed Kepler planets missing from the KOI table; KIC from the nearest Kepler stellar-table entry."""
    n = pd.read_csv(CATALOGS / "nea_kepler_pscomppars.csv")
    n = n[n.pl_name.isin(EXTRA)]
    ks = pd.read_csv(CATALOGS / "kepler_stellar.csv").drop_duplicates("kepid")
    rows = []
    for r in n.itertuples():
        d = np.hypot((ks.ra - r.ra) * np.cos(np.radians(r.dec)), ks.dec - r.dec) * 3600
        i = d.idxmin()
        if d[i] > 2:
            print(f"no KIC within 2 arcsec for {r.pl_name}", flush=True)
            continue
        kic = int(ks.kepid[i])
        same = koi[(koi.tic == kic) & (np.abs(koi.period / r.pl_orbper - 1) < 0.01)]
        if len(same):
            continue
        mp = r.pl_bmasse if np.isfinite(r.pl_bmasse) else np.nan
        t0, t0_err = r.pl_tranmid - BTJD0, r.pl_tranmiderr1
        if not np.isfinite(t0) and r.pl_name in MEASURED_T0:
            t0, t0_err = MEASURED_T0[r.pl_name][0] + BKJD0 - BTJD0, MEASURED_T0[r.pl_name][1]
        rows.append(dict(pid=r.pl_name, tic=kic, toi=np.nan, pl_name=r.pl_name, disp="CONFIRMED",
                         period=r.pl_orbper, period_err=r.pl_orbpererr1, t0=t0,
                         t0_err=t0_err, dur_hr=r.pl_trandur, depth_ppm=r.pl_trandep * 1e4,
                         rp_re=r.pl_rade, mp_me=mp, rs=r.st_rad, ms=r.st_mass, teff=r.st_teff, logg=r.st_logg,
                         tmag=r.sy_kepmag, ra=r.ra, dec=r.dec, toi_sectors="",
                         controversial=int(r.pl_controv_flag) if np.isfinite(r.pl_controv_flag) else 0,
                         teq=r.pl_eqt, insol=r.pl_insol, koi_snr=np.nan,
                         mp_source="catalog(NEA)" if np.isfinite(mp) else "", source="NEA"))
    return pd.DataFrame(rows)


def samples(planets):
    """Planet ids of the two samples (circumbinary planets excluded)."""
    p = planets[~planets.pl_name.isin(CIRCUMBINARY)]
    giant = p.rp_re.between(0.5 * R_JUP_RE, 2 * R_JUP_RE)
    cool = (p.insol < 1) | (p.teq < 300) | (p.period > 400)
    bench = p.pl_name.isin(BENCHMARKS)
    giants = p[(giant & cool) | bench]
    p10 = p[(p.period >= 10) | bench]
    return giants, p10


def build_catalog():
    RESULTS.mkdir(parents=True, exist_ok=True)
    koi = load_koi()
    ext = load_extra(koi)
    planets = catalog.fill_physical(pd.concat([koi, ext], ignore_index=True))
    planets["benchmark"] = planets.pl_name.map(BENCHMARKS).fillna("")
    planets = planets.sort_values(["tic", "period"]).reset_index(drop=True)
    planets.to_csv(RESULTS / "planets.csv", index=False)
    stars = planets.groupby("tic").agg(
        tmag=("tmag", "first"), n_planets=("pid", "count"), ra=("ra", "first"), dec=("dec", "first"),
        ecl_lat=("ecl_lat", "first"), pids=("pid", lambda s: ";".join(s))).reset_index()
    stars.to_csv(RESULTS / "targets.csv", index=False)
    giants, p10 = samples(planets)
    giants[["pid", "tic", "pl_name", "disp", "period", "rp_re", "teq", "insol", "tmag", "benchmark"]].to_csv(
        RESULTS / "sample_giants.csv", index=False)
    p10[["pid", "tic", "pl_name", "disp", "period", "rp_re", "tmag", "benchmark"]].to_csv(
        RESULTS / "sample_p10.csv", index=False)
    print(f"planets: {len(planets)} ({planets.source.value_counts().to_dict()}), stars: {len(stars)}")
    print(f"giants sample: {len(giants)} planets on {giants.tic.nunique()} stars; "
          f"P >= 10 d sample: {len(p10)} planets on {p10.tic.nunique()} stars")
    return planets


# ----------------------------------------------------------------------------------------- download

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


def list_files(kic):
    k9 = f"{int(kic):09d}"
    url = KEPLER_DIR.format(p=k9[:4], k=k9)
    r = _get(url)
    if r is None:
        return url, []
    return url, sorted({m.group(1) for m in FILE_RE.finditer(r.text) if m.group(2) == k9})


def fetch_star(kic):
    """Download every long-cadence light curve of one star; returns manifest rows."""
    url, names = list_files(kic)
    d = RAW_KEPLER / f"{int(kic):09d}"
    d.mkdir(parents=True, exist_ok=True)
    rows = []
    for name in names:
        path = d / name
        status, nbytes = "ok", 0
        if not lcmod.file_ok(path):
            tmp = path.with_name(path.name + ".part")
            try:
                r = _get(url + name, stream=True)
                with open(tmp, "wb") as fh:
                    for chunk in r.iter_content(1 << 20):
                        fh.write(chunk)
                tmp.rename(path)
            except (requests.RequestException, OSError, AttributeError) as e:
                status = f"error: {type(e).__name__}"
        if lcmod.file_ok(path):
            nbytes = path.stat().st_size
            try:
                quarter = int(fits.getheader(path, 0).get("QUARTER", -1))
            except (OSError, ValueError):
                quarter, status = -1, "unreadable"
        else:
            quarter, status = -1, status if status != "ok" else "incomplete"
        rows.append(dict(tic=int(kic), sector=quarter, product="KEPLER-LC", filename=name, url=url + name,
                         path=str(path.relative_to(DATA)), status=status, bytes=nbytes))
    return rows


def download(kics, workers=8):
    """Fetch the light curves of the given stars and merge them into the run's manifest."""
    old = pd.read_csv(MANIFEST) if MANIFEST.exists() else pd.DataFrame()
    todo = sorted(set(int(k) for k in kics))
    t0, rows, done = time.time(), [], 0
    with cf.ThreadPoolExecutor(workers) as ex:
        for res in ex.map(fetch_star, todo):
            rows.extend(res)
            done += 1
            if done % 50 == 0 or done == len(todo):
                gb = sum(r["bytes"] for r in rows) / 1e9
                print(f"{done}/{len(todo)} stars, {len(rows)} files, {gb:.2f} GB, {(time.time() - t0) / 60:.1f} min",
                      flush=True)
    new = pd.DataFrame(rows)
    man = pd.concat([old[~old.tic.isin(todo)] if len(old) else old, new], ignore_index=True)
    man = man[man.status == "ok"] if "status" in man else man
    man.to_csv(MANIFEST, index=False)
    bad = new[new.status != "ok"]
    print(f"manifest: {len(man)} files for {man.tic.nunique()} stars; {len(bad)} files failed", flush=True)
    return man


def main(args):
    if not args or args[0] == "catalog":
        build_catalog()
    elif args[0] == "download":
        which = args[1] if len(args) > 1 else "giants"
        s = pd.read_csv(RESULTS / f"sample_{which}.csv")
        download(s.tic.unique(), workers=int(args[2]) if len(args) > 2 else 8)


if __name__ == "__main__":
    main(sys.argv[1:])
