"""Download light curves of the target stars for the configured sectors.

Primary: SPOC 2-min light curves. URLs are taken from MAST's per-sector bulk-download
scripts, which are parsed as text (never executed). Fallback: QLP full-frame-image light
curves (200 s) for (star, sector) pairs without 2-min data. TESS-SPOC FFI light curves
are not yet released for these sectors; the query asks for them anyway.
"""
import concurrent.futures as cf
import re
import time

import pandas as pd
import requests
from astroquery.mast import Observations

from .config import MANIFEST, MAST_BULK, MAST_DOWNLOAD, MAST_SCRIPTS, RAW, RESULTS, SECTORS

LINE_RE = re.compile(r"-o\s+(\S+)\s+(https://\S+)\s*$")
NAME_RE = re.compile(r"-s(\d{4})-(\d{16})-\d{4}-s_lc\.fits$")
SESSION = requests.Session()
SESSION.headers["User-Agent"] = "exomoons-pipeline/0.1"


def _fetch_script(sector):
    path = MAST_SCRIPTS / f"tesscurl_sector_{sector}_lc.sh"
    if path.exists() and path.stat().st_size > 0:
        return
    for attempt in range(5):
        try:
            r = SESSION.get(MAST_BULK.format(s=sector), timeout=300)
            r.raise_for_status()
            path.write_text(r.text)
            return
        except requests.RequestException:
            if attempt == 4:
                raise
            time.sleep(5 * (attempt + 1))


def fetch_scripts():
    MAST_SCRIPTS.mkdir(parents=True, exist_ok=True)
    with cf.ThreadPoolExecutor(8) as ex:
        list(ex.map(_fetch_script, SECTORS))


def spoc_table(tics):
    rows = []
    for s in SECTORS:
        for line in (MAST_SCRIPTS / f"tesscurl_sector_{s}_lc.sh").read_text().splitlines():
            m = LINE_RE.search(line)
            if not m:
                continue
            name, url = m.groups()
            k = NAME_RE.search(name)
            if not k or "/" in name:
                continue
            tic = int(k.group(2))
            if tic in tics:
                rows.append((tic, int(k.group(1)), "SPOC-2min", name, url))
    return pd.DataFrame(rows, columns=["tic", "sector", "product", "filename", "url"])


def hlsp_table(tics, have_2min, sectors=SECTORS):
    frames, tl = [], [str(t) for t in sorted(tics)]
    for i in range(0, len(tl), 300):
        obs = Observations.query_criteria(obs_collection="HLSP", provenance_name=["TESS-SPOC", "QLP"],
                                          target_name=tl[i:i + 300], sequence_number=sectors)
        if len(obs):
            frames.append(obs.to_pandas()[["target_name", "provenance_name", "sequence_number", "dataURL", "obsid"]])
    columns = ["tic", "sector", "product", "filename", "url"]
    if not frames:
        return pd.DataFrame(columns=columns)
    obs = pd.concat(frames, ignore_index=True).rename(columns={"target_name": "tic", "sequence_number": "sector"})
    obs[["tic", "sector"]] = obs[["tic", "sector"]].astype(int)
    obs = obs[~obs.set_index(["tic", "sector"]).index.isin(have_2min)]
    # MAST can report a target-pixel file or multi-sector validation time series as an observation's
    # representative product. Neither is a sector light curve. A pixel observation can have a separate LC.
    df = obs[obs.dataURL.str.endswith(("_lc.fits", "_llc.fits"), na=False)].copy()
    have_spoc = df.loc[df.provenance_name.eq("TESS-SPOC")].set_index(["tic", "sector"]).index
    pixels = obs[obs.provenance_name.eq("TESS-SPOC") & obs.dataURL.str.endswith("_tp.fits", na=False)
                 & ~obs.set_index(["tic", "sector"]).index.isin(have_spoc)]
    extra = []
    for r in pixels.itertuples():
        name = r.dataURL.rsplit("/", 1)[-1].removesuffix("_tp.fits") + "_lc.fits"
        products = Observations.get_product_list(str(r.obsid)).to_pandas()
        for uri in products.loc[products.productFilename.eq(name), "dataURI"].drop_duplicates():
            extra.append(dict(tic=r.tic, sector=r.sector, provenance_name="TESS-SPOC", dataURL=uri))
    if extra:
        df = pd.concat([df, pd.DataFrame(extra)], ignore_index=True)
    # Prefer TESS-SPOC over QLP when both exist; skip pairs that already have 2-min data.
    df["rank"] = (df.provenance_name != "TESS-SPOC").astype(int)
    df = df.sort_values(["rank", "dataURL"], kind="stable").drop_duplicates(["tic", "sector"])
    return pd.DataFrame({
        "tic": df.tic, "sector": df.sector, "product": df.provenance_name,
        "filename": df.dataURL.str.rsplit("/", n=1).str[-1],
        "url": [MAST_DOWNLOAD.format(uri=u) for u in df.dataURL],
    })


def _valid_fits(path):
    return path.exists() and path.stat().st_size > 0 and path.stat().st_size % 2880 == 0


def download_one(row, retries=4, root=RAW):
    dest = root / f"s{row.sector:04d}" / row.filename
    if _valid_fits(dest):
        return "ok", dest.stat().st_size
    dest.parent.mkdir(parents=True, exist_ok=True)
    tmp = dest.with_suffix(".part")
    for attempt in range(retries):
        try:
            with SESSION.get(row.url, stream=True, timeout=120) as r:
                r.raise_for_status()
                with open(tmp, "wb") as f:
                    for chunk in r.iter_content(1 << 20):
                        f.write(chunk)
            if not _valid_fits(tmp):
                raise IOError("truncated FITS")
            tmp.rename(dest)
            return "ok", dest.stat().st_size
        except Exception as e:  # noqa: BLE001 - retry on any network/IO failure
            err = f"failed: {type(e).__name__}"
            time.sleep(2 * (attempt + 1))
    tmp.unlink(missing_ok=True)
    return err, 0


def build_manifest():
    tics = set(pd.read_csv(RESULTS / "targets.csv").tic.astype(int))
    fetch_scripts()
    spoc = spoc_table(tics)
    have = pd.MultiIndex.from_frame(spoc[["tic", "sector"]])
    hlsp = hlsp_table(tics, have)
    # star by star, so that stars complete one after another and can be searched while the rest downloads
    man = pd.concat([spoc, hlsp], ignore_index=True).sort_values(["tic", "sector"]).reset_index(drop=True)
    man["path"] = [f"raw/s{s:04d}/{f}" for s, f in zip(man.sector, man.filename)]
    man["status"], man["bytes"] = "pending", 0
    return man


def run(workers=24):
    man = build_manifest()
    man.to_csv(MANIFEST, index=False)
    print(f"{len(man)} files for {man.tic.nunique()} stars:", man["product"].value_counts().to_dict(), flush=True)
    t0, done, nbytes = time.time(), 0, 0
    with cf.ThreadPoolExecutor(workers) as ex:
        futs = {ex.submit(download_one, r): i for i, r in enumerate(man.itertuples())}
        for fut in cf.as_completed(futs):
            i = futs[fut]
            man.at[i, "status"], man.at[i, "bytes"] = fut.result()
            done += 1
            nbytes += man.at[i, "bytes"]
            if done % 500 == 0 or done == len(man):
                el = time.time() - t0
                print(f"{done}/{len(man)}  {nbytes / 1e9:.2f} GB  {el / 60:.1f} min", flush=True)
                man.to_csv(MANIFEST, index=False)
    man.to_csv(MANIFEST, index=False)
    print(man.groupby(["product", "status"]).size())


if __name__ == "__main__":
    run()
