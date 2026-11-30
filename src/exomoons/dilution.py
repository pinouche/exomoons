"""Put a star's data products on one transit depth before the moon tests.

SPOC 2-min, TESS-SPOC and QLP light curves remove the light of neighbouring stars in different ways
(their own apertures and contamination estimates), so one planet's transit can be deeper in one
product than in another. In the first 4,319 stars of the full-archive run, 87 of the 711 planets with
transits in two or more products differed by more than 3 sigma and 5 %, and 55 % of those gave a
Pandora hit, against 9 % of the others. A moon cannot make the depth depend on the data product.

The depth of each (product, cadence) group is measured with per-transit fits of the star's
highest-SNR planet. A group whose depth differs significantly from the reference group (SPOC 2-min
when present) is rescaled about the out-of-transit level, which is what a dilution correction does
(f -> 1 + (f - 1) / D, errors / D). A group off by more than a factor of 3 is dropped instead: its
aperture is then dominated by another source.

Sector mode (config.DIL_MODE = "sector", EXOMOONS_DIL=sector). Depth differences below the thresholds above
stay in the data, and so do differences between sectors of one product (aperture and contamination estimates
change from sector to sector). Pandora can fit them with a moon whose period divides the planet's (it is then
in the same place at every transit of a sector and moves only across the gaps between sectors). In sector
mode every (sector, product, cadence) group with a measured depth (> 3 sigma) is put on the reference depth,
with no significance or size threshold: the reference is the weighted mean depth of the SPOC 2-min groups, or
of all groups without SPOC 2-min data. Groups without a measured depth are left as they are. This also absorbs
the part of a real moon's signal that changes the mean depth of a sector, most for planets with one or two
transits per sector; end-to-end injections measure that cost.
"""
from collections import Counter

import numpy as np

from . import transit as tr
from .config import DIL_MODE

MIN_Z = 3.0        # a depth difference must be this significant ...
MIN_FRAC = 0.05    # ... and at least this large to be corrected
MAX_FACTOR = 3.0   # beyond this factor the group is dropped instead of rescaled
MIN_COV = 0.8      # in-transit coverage of a transit used for the depths
REF = "SPOC-2min/120"


def group_labels(lcd, per_sector=False):
    """'product/cadence' of every point ('S<sector>/product/cadence' with per_sector)."""
    prod = dict(lcd.meta.get("sectors", []))
    lab = np.empty(len(lcd.time), dtype=object)
    for s in np.unique(lcd.sector):
        m = lcd.sector == s
        for c in np.unique(lcd.cadence_s[m]):
            k = f"{prod.get(int(s), '?')}/{int(c)}"
            lab[m & (lcd.cadence_s == c)] = f"S{int(s)}/{k}" if per_sector else k
    return lab


def _product(label):
    """'product/cadence' part of a group label (drops the 'S<sector>/' prefix of sector mode)."""
    return label.split("/", 1)[1] if label.startswith("S") and label.count("/") == 2 else label


def _sector_reference(usable):
    """Sector mode's reference depth: the weighted mean of the SPOC 2-min groups, else of all groups."""
    ref = [k for k in usable if _product(k) == REF] or list(usable)
    m, e = np.array([usable[k][:2] for k in ref]).T
    w = e ** -2
    return ("mean of " + (REF if _product(ref[0]) == REF else "all groups"),
            float(np.sum(w * m) / np.sum(w)), float(np.sum(w) ** -0.5))


def group_depths(lcd, flat, sig, ok, g, lab):
    """Weighted mean transit depth of each group (mean, error, number of transits), from per-transit
    fits on the first detrending. The error is inflated by the scatter between transits."""
    half = 0.5 * g["T14"] + max(g["T14"], 0.2)
    sel = (ok & np.isfinite(flat) & np.isfinite(sig) & (sig > 0)
           & (np.abs(tr.phase(lcd.time, g["T0"], g["P"])) < half))
    t, f, e, cad, lb = lcd.time[sel], flat[sel], sig[sel], lcd.cadence_s[sel], lab[sel]
    intr = np.abs(tr.phase(t, g["T0"], g["P"])) < 0.5 * g["T14"]
    if not intr.any():
        return {}
    epochs = np.unique(np.round((t[intr] - g["T0"]) / g["P"]).astype(int))
    per = {}
    for r in tr.fit_all_transits(t, f, e, cad, g, epochs, half):
        d, de = r.get("delta", np.nan), r.get("delta_err", np.nan)
        if not (np.isfinite(d) and np.isfinite(de) and de > 0) or r["cov_in"] < MIN_COV or r.get("at_edge"):
            continue
        m = np.abs(t - r["Tc_pred"]) < 0.5 * g["T14"]
        per.setdefault(Counter(lb[m]).most_common(1)[0][0], []).append((d, de))
    out = {}
    for k, v in per.items():
        d, de = np.array(v).T
        w = de ** -2
        mean = np.sum(w * d) / np.sum(w)
        err = np.sum(w) ** -0.5
        if len(d) > 1:
            err *= max(1.0, np.sqrt(np.sum(w * (d - mean) ** 2) / (len(d) - 1)))
        out[k] = (float(mean), float(err), int(len(d)))
    return out


def correct(lcd, flat, sig, ok, fits, pl, max_planets=2, mode=None):
    """Rescale or drop the groups whose transit depth disagrees with the reference group (mode "group"), or
    put every sector's group on the reference depth (mode "sector"; default: config.DIL_MODE).

    fits: {pid: (global fit or None, status)}. Returns (lcd, info); lcd is a new LightCurve when
    anything changed, and info['dil_applied'] says so."""
    mode = mode or DIL_MODE
    per_sector = mode == "sector"
    info = dict(dil_checked=True, dil_applied=False, dil_planet="", dil_ref="", dil_groups="",
                dil_rescaled="", dil_dropped="")
    if per_sector:
        info["dil_mode"] = mode
    lab = group_labels(lcd, per_sector)
    if len(set(lab)) < 2:
        return lcd, info
    order = sorted(((g["snr"], pid) for pid, (g, why) in fits.items() if g is not None and why == "ok"),
                   reverse=True)
    dep = {}
    for _, pid in order[:max_planets]:
        dep = group_depths(lcd, flat, sig, ok, fits[pid][0], lab)
        dep = {k: v for k, v in dep.items() if v[0] > 0}
        if len(dep) >= 2:
            info["dil_planet"] = pid
            break
    if len(dep) < 2:
        return lcd, info
    usable = {k: v for k, v in dep.items() if v[0] > 3 * v[1]}
    if not usable:
        return lcd, info
    if per_sector:
        ref, m0, e0 = _sector_reference(usable)
    else:
        ref = REF if REF in usable else max(usable, key=lambda k: (usable[k][0] / usable[k][1]) ** 2)
        m0, e0, _ = usable[ref]
    info["dil_ref"] = ref
    scale, drop, desc = {}, [], []
    for k, (m, e, n) in sorted(dep.items()):
        D = m / m0
        sD = abs(D) * np.hypot(e / m, e0 / m0)
        desc.append(f"{k}:{D:.3f}+-{sD:.3f}(n={n})")
        if per_sector:
            if k not in usable:  # depth not measured: left as it is
                continue
        elif k == ref or not (abs(D - 1) > MIN_FRAC and abs(D - 1) > MIN_Z * sD):
            continue
        if 1 / MAX_FACTOR <= D <= MAX_FACTOR:
            scale[k] = D
        else:
            drop.append(k)
    info["dil_groups"] = "; ".join(desc)
    if not scale and not drop:
        return lcd, info
    flux, err = lcd.flux.copy(), lcd.err.copy()
    for k, D in scale.items():
        m = lab == k
        flux[m] = 1 + (flux[m] - 1) / D
        err[m] = err[m] / D
    out = lcd.select(np.ones(len(lcd.time), bool))
    out.flux, out.err = flux, err
    if drop:
        out = out.select(~np.isin(lab, drop))
    info.update(dil_applied=True, dil_rescaled="; ".join(f"{k}:{D:.3f}" for k, D in scale.items()),
                dil_dropped="; ".join(drop))
    return out, info
