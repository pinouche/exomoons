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
"""
from collections import Counter

import numpy as np

from . import transit as tr

MIN_Z = 3.0        # a depth difference must be this significant ...
MIN_FRAC = 0.05    # ... and at least this large to be corrected
MAX_FACTOR = 3.0   # beyond this factor the group is dropped instead of rescaled
MIN_COV = 0.8      # in-transit coverage of a transit used for the depths
REF = "SPOC-2min/120"


def group_labels(lcd):
    """'product/cadence' of every point."""
    prod = dict(lcd.meta.get("sectors", []))
    lab = np.empty(len(lcd.time), dtype=object)
    for s in np.unique(lcd.sector):
        m = lcd.sector == s
        for c in np.unique(lcd.cadence_s[m]):
            lab[m & (lcd.cadence_s == c)] = f"{prod.get(int(s), '?')}/{int(c)}"
    return lab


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


def correct(lcd, flat, sig, ok, fits, pl, max_planets=2):
    """Rescale or drop the groups whose transit depth disagrees with the reference group.

    fits: {pid: (global fit or None, status)}. Returns (lcd, info); lcd is a new LightCurve when
    anything changed, and info['dil_applied'] says so."""
    info = dict(dil_checked=True, dil_applied=False, dil_planet="", dil_ref="", dil_groups="",
                dil_rescaled="", dil_dropped="")
    lab = group_labels(lcd)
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
    ref = REF if REF in usable else max(usable, key=lambda k: (usable[k][0] / usable[k][1]) ** 2)
    m0, e0, _ = usable[ref]
    info["dil_ref"] = ref
    scale, drop, desc = {}, [], []
    for k, (m, e, n) in sorted(dep.items()):
        D = m / m0
        sD = abs(D) * np.hypot(e / m, e0 / m0)
        desc.append(f"{k}:{D:.3f}+-{sD:.3f}(n={n})")
        if k == ref or not (abs(D - 1) > MIN_FRAC and abs(D - 1) > MIN_Z * sD):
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
