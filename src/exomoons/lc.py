"""Load and clean the downloaded light curves of one star."""
from dataclasses import dataclass, field

import numpy as np
import pandas as pd
from astropy.io import fits

from .config import BKJD0, BTJD0, DATA, MANIFEST

# lightkurve's default TESS bitmask: attitude tweak, safe mode, coarse/Earth point, Argabrightening,
# momentum dump, manual exclude, impulsive outlier, bad calibration.
SPOC_BITMASK = 17087
# lightkurve's default Kepler bitmask: attitude tweak, safe mode, coarse/Earth point, desaturation, manual
# exclude, detector anomaly, no data, thruster firing.
KEPLER_BITMASK = 1130799
DESAT_BIT = 32  # reaction-wheel desaturation (momentum dump) in both missions


@dataclass
class LightCurve:
    tic: int
    time: np.ndarray      # BTJD
    flux: np.ndarray      # normalised (median 1 per sector)
    err: np.ndarray
    sector: np.ndarray
    cadence_s: np.ndarray  # 120 (SPOC) or 200 (QLP)
    centr1: np.ndarray     # flux-weighted centroid column [pix]
    centr2: np.ndarray     # flux-weighted centroid row [pix]
    bkg: np.ndarray        # background flux in the aperture (normalised by the sector's median flux)
    dump_times: np.ndarray  # momentum dumps (reaction-wheel desaturations)
    meta: dict = field(default_factory=dict)
    sap: np.ndarray = None  # simple-aperture flux (normalised per sector) where every file has it; for the SAP rerun

    def __len__(self):
        return len(self.time)

    def select(self, m):
        out = LightCurve(self.tic, *(getattr(self, k)[m] for k in
                         ["time", "flux", "err", "sector", "cadence_s", "centr1", "centr2", "bkg"]),
                         self.dump_times, dict(self.meta), None if self.sap is None else self.sap[m])
        return out


TESS_CADENCES = (20.0, 120.0, 200.0, 600.0, 1800.0)


def cadence_s(hdr, t):
    """Exposure cadence [s] from the header (TIMEDEL) or the time stamps, snapped to TESS's cadences
    (2-min targets; full-frame images every 30 min in sectors 1-26, 10 min in 27-55, 200 s from 56)."""
    td = hdr.get("TIMEDEL")
    if td is not None and np.isfinite(td) and td > 0:
        c = td * 86400
    else:
        dt = np.diff(t[np.isfinite(t)])
        c = float(np.median(dt[dt > 0])) * 86400 if np.any(dt > 0) else 120.0
    for v in TESS_CADENCES:
        if abs(c - v) / v < 0.1:
            return v
    return float(round(c))


def _col(d, name):
    return np.asarray(d[name], float) if name in d.names else np.full(len(d), np.nan)


def _read_one(path, product, sector):
    if product.startswith("COROT"):  # CoRoT N2 light curves (no per-point errors, 32-s cadences binned to 512 s)
        from .corot import read_n2
        return read_n2(path, sector)
    if product.startswith("JWST"):  # JWST stage-3 white-light curves (JWST run, jwst.py)
        from .jwst import read_whtlt
        return read_whtlt(path, sector, product)
    if product in ("K2SFF", "EVEREST"):  # K2 high-level light curves (multi-instrument study, multi.py)
        from .multi import read_k2
        return read_k2(path, product, sector)
    with fits.open(path, memmap=False) as h:
        d, hdr = h[1].data, h[1].header
        t = np.asarray(d["TIME"], float)
        q = np.asarray(d["QUALITY" if "QUALITY" in d.names else "SAP_QUALITY"], np.int64)  # Kepler: SAP_QUALITY
        cad = cadence_s(hdr, t)
        if product == "QLP":
            # QLP renamed its detrended flux from KSPSAP_FLUX to DET_FLUX in later releases
            fcol = "DET_FLUX" if "DET_FLUX" in d.names else "KSPSAP_FLUX"
            f, e = _col(d, fcol), _col(d, fcol + "_ERR")
            c1, c2, bkg = _col(d, "SAP_X"), _col(d, "SAP_Y"), _col(d, "SAP_BKG")
            good = q == 0
            crowd = np.nan
        elif product.startswith("KEPLER"):  # Kepler SOC light curves (same layout as SPOC); TIME in BKJD
            t = t + (BKJD0 - BTJD0)
            td = hdr.get("TIMEDEL")  # 1765.5 s long cadence, 58.8 s short cadence (not snapped to TESS values)
            cad = float(round(td * 86400)) if td else cad
            f, e = _col(d, "PDCSAP_FLUX"), _col(d, "PDCSAP_FLUX_ERR")
            c1, c2, bkg = _col(d, "MOM_CENTR1"), _col(d, "MOM_CENTR2"), _col(d, "SAP_BKG")
            good = (q & KEPLER_BITMASK) == 0
            crowd = hdr.get("CROWDSAP", np.nan)
        else:  # SPOC 2-min and TESS-SPOC full-frame-image light curves share the SPOC format
            f, e = _col(d, "PDCSAP_FLUX"), _col(d, "PDCSAP_FLUX_ERR")
            c1, c2, bkg = _col(d, "MOM_CENTR1"), _col(d, "MOM_CENTR2"), _col(d, "SAP_BKG")
            good = (q & SPOC_BITMASK) == 0
            crowd = hdr.get("CROWDSAP", np.nan)
        sap = _col(d, "SAP_FLUX") if product != "QLP" else np.full(len(t), np.nan)
        dumps = t[((q & DESAT_BIT) != 0) & np.isfinite(t)]
        ok = good & np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        if ok.sum() < 100:
            return None
        med = np.nanmedian(f[ok])
        if not np.isfinite(med) or med <= 0:
            return None
        n = int(ok.sum())
        smed = np.nanmedian(sap[ok]) if np.isfinite(sap[ok]).any() else np.nan
        return dict(time=t[ok], flux=f[ok] / med, err=e[ok] / med, sector=np.full(n, sector),
                    sap=sap[ok] / smed if np.isfinite(smed) and smed > 0 else np.full(n, np.nan),
                    cadence_s=np.full(n, cad), centr1=c1[ok], centr2=c2[ok], bkg=bkg[ok] / med,
                    dumps=dumps, crowdsap=crowd)


def file_ok(path):
    """A complete FITS file (size is a multiple of the 2880-byte FITS block); a non-empty text table (JWST .ecsv)."""
    if path.suffix == ".ecsv":
        return path.exists() and path.stat().st_size > 100
    return path.exists() and path.stat().st_size > 0 and path.stat().st_size % 2880 == 0


def load(tic, manifest):
    rows = manifest[manifest.tic == tic]
    parts, dumps, crowd, sectors = [], [], {}, []
    for r in rows.itertuples():
        if not file_ok(DATA / r.path):
            continue
        try:
            p = _read_one(DATA / r.path, r.product, r.sector)
        except (OSError, KeyError, ValueError):
            p = None
        if p is None:
            continue
        parts.append(p)
        dumps.append(p["dumps"])
        crowd[int(r.sector)] = p["crowdsap"]
        sectors.append((int(r.sector), r.product))
    if not parts:
        return None
    cat = {k: np.concatenate([p[k] for p in parts]) for k in
           ["time", "flux", "err", "sector", "cadence_s", "centr1", "centr2", "bkg", "sap"]}
    # Conflicting equal-time samples have no defensible row-order priority.
    # Retain exact copies once. Drop ambiguous ties with identical uncertainty
    # rather than select by measured flux, which would bias transit depths.
    o = np.lexsort((cat["err"], cat["time"]))
    cat = {k: v[o] for k, v in cat.items()}
    # Drop duplicate time stamps (none expected; protects the per-transit fits).
    keep = np.concatenate([[True], np.diff(cat["time"]) > 0])
    tied = (np.diff(cat["time"]) == 0) & (np.diff(cat["err"]) == 0)
    if tied.any():
        disagree = np.zeros_like(tied)
        for values in cat.values():
            a, b = values[:-1], values[1:]
            disagree |= (a != b) & ~(np.isnan(a) & np.isnan(b))
        bad_times = cat["time"][:-1][tied & disagree]
        keep &= ~np.isin(cat["time"], bad_times)
    if not keep.any():
        return None
    cat = {k: v[keep] for k, v in cat.items()}
    return LightCurve(tic, **cat, dump_times=np.sort(np.concatenate(dumps)),
                      meta=dict(crowdsap=crowd, sectors=sectors,
                                time_references=sorted({p["time_reference"] for p in parts if "time_reference" in p}),
                                mixed_cadence=any(p.get("mixed_cadence", False) for p in parts)))


def load_manifest():
    return pd.read_csv(MANIFEST)
