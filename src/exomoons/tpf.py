"""Pixel-level check for surviving candidates: is the transit on the target star?

Downloads the SPOC target pixel files for the star's 2-min sectors and compares the flux-weighted
centroid of the in-transit difference image (out-of-transit minus in-transit) with that of the
out-of-transit image, which is dominated by the target. An offset of more than ~1 pixel (21") means
the dip comes from a neighbouring star.
"""
from types import SimpleNamespace

import numpy as np
import pandas as pd
from astropy.io import fits

from . import download
from .config import MANIFEST, MAST_DOWNLOAD, TPF

PIX_ARCSEC = 21.0


def fetch(tic):
    man = pd.read_csv(MANIFEST)
    rows = man[(man.tic == tic) & (man["product"] == "SPOC-2min")]
    paths = []
    for r in rows.itertuples():
        name = r.filename.replace("_lc.fits", "_tp.fits")
        job = SimpleNamespace(sector=int(r.sector), filename=name,
                              url=MAST_DOWNLOAD.format(uri="mast:TESS/product/" + name))
        status, _ = download.download_one(job, root=TPF)
        if status == "ok":
            paths.append(TPF / f"s{job.sector:04d}" / name)
    return paths


def centroid(img):
    img = np.where(np.isfinite(img), img, 0)
    y, x = np.indices(img.shape)
    w = np.clip(img, 0, None)
    s = w.sum()
    return (float((w * x).sum() / s), float((w * y).sum() / s)) if s > 0 else (np.nan, np.nan)


def difference_offset(paths, centres, T14):
    """Mean offset [arcsec] between difference-image and out-of-transit centroids, with its scatter."""
    offs = []
    for p in paths:
        with fits.open(p, memmap=False) as h:
            d = h[1].data
            t, flux, q = d["TIME"], d["FLUX"], d["QUALITY"]
            ok = np.isfinite(t) & (q == 0)
            t, flux = t[ok], flux[ok]
        for c in centres:
            dt = np.abs(t - c)
            intr, oot = dt < 0.35 * T14, (dt > 0.75 * T14) & (dt < 1.75 * T14)
            if intr.sum() < 5 or oot.sum() < 10:
                continue
            out_img = np.nanmedian(flux[oot], axis=0)
            diff = out_img - np.nanmedian(flux[intr], axis=0)
            (xd, yd), (xo, yo) = centroid(diff), centroid(out_img)
            offs.append((xd - xo, yd - yo))
    if len(offs) < 2:
        return dict(n_transits_pix=len(offs))
    o = np.array(offs) * PIX_ARCSEC
    mean = o.mean(axis=0)
    err = o.std(axis=0, ddof=1) / np.sqrt(len(o))
    r = float(np.hypot(*mean))
    return dict(n_transits_pix=len(o), offset_arcsec=r,
                offset_sigma=float(r / max(np.hypot(*err), 1e-9)))
