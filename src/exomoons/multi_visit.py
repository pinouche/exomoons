"""CHEOPS and JWST visits of the multi-instrument study: one transit per visit, fitted with the planet's transit
shape from its best long-baseline instrument and the visit's own systematics.

CHEOPS (DRP light curves from DACE, default aperture): unflagged points (event == 0); the systematics are a
quadratic in time, the first three harmonics of the roll angle (the field rotates once per 98.8-min orbit, and
nearby stars, smear and stray light follow the roll), and the background and centroid offsets (the usual
CHEOPS decorrelation, e.g. pycheops).
JWST (STScI stage-3 white-light curves, _whtlt.ecsv, BJD_TDB): the first 20 min dropped (detector settling), then
per exposure segment an offset, a slope, a curvature and an exponential ramp.

The transit model is the reference template (shape g(dt) from that instrument's global fit) with a free
mid-time, duration stretch and depth (as transit.fit_single), and the systematics' coefficients solved linearly at
every step. Errors: the larger of the curvature error and the profile half-width at delta chi2 = max(1, chi2_red),
times the red-noise factor beta of the residuals (time-averaging over the ingress duration).

    python -m exomoons.multi_visit WORKERS
Products: results_multi/products/<planet>/{cheops,jwst}/{summary.json, transits.csv, visits.npz}
"""
import json
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from . import multi, search, transit as tr
from .config import BTJD0, DATA, ROOT
from .physics import R_SUN, ld_quadratic, semi_major_axis

PROD = multi.OUT / "products"
JWST_SETTLE_D = 20 / 1440
CHEOPS_ORBIT_D = 98.77 / 1440


# ------------------------------------------------------------------------------------------- data

def load_cheops(path):
    d = np.load(DATA / path)
    ok = (d["event"] == 0) & np.isfinite(d["flux"]) & np.isfinite(d["time"]) & (d["flux"] > 0)
    for k in ("cosmic", "saa", "earth", "moon"):
        if k in d:
            ok &= d[k] == 0
    if ok.sum() < 30:
        return None
    t, f = d["time"][ok], d["flux"][ok]
    med = np.median(f)
    f = f / med
    e = d["err"][ok] / med
    phi = np.radians(d["roll"][ok])
    cols = [np.sin(k * phi) for k in (1, 2, 3)] + [np.cos(k * phi) for k in (1, 2, 3)]
    for k in ("bkg", "cx", "cy"):
        x = d[k][ok]
        s = np.std(x)
        cols.append((x - np.mean(x)) / s if np.isfinite(s) and s > 0 else np.zeros_like(x))
    seg = np.zeros(len(t), int)
    return dict(t=t, f=f, e=e, extra=np.array(cols).T, seg=seg, cad_s=float(np.median(np.diff(t)) * 86400))


def load_jwst(path):
    from astropy.table import Table
    tab = Table.read(DATA / path, format="ascii.ecsv")
    cols = tab.colnames
    # column layouts: whitelight_flux; NIRSpec's two detectors (_NRS1, _NRS2: one spectrum split in wavelength,
    # summed when both are there); NIRISS SOSS orders (order 1 only: the others are faint or partly missing)
    if "BJD_TDB" in cols:
        t = np.asarray(tab["BJD_TDB"], float)
    else:
        t = np.asarray(tab["BJD_TDB_NRS1"], float)
    if "whitelight_flux" in cols:
        f = np.asarray(tab["whitelight_flux"], float)
    elif "whitelight_flux_NRS1" in cols:
        f = np.asarray(tab["whitelight_flux_NRS1"], float)
        if "whitelight_flux_NRS2" in cols and "BJD_TDB_NRS2" in cols:
            f2 = np.asarray(tab["whitelight_flux_NRS2"], float)
            t2 = np.asarray(tab["BJD_TDB_NRS2"], float)
            if len(t2) == len(t) and np.nanmax(np.abs(t2 - t)) < 1e-5 and np.isfinite(f2).mean() > 0.9:
                f = f + np.nan_to_num(f2, nan=np.nan)
    else:
        f = np.asarray(tab["whitelight_flux_order_1"], float)
    t = t + 2400000.5 - BTJD0
    ok = np.isfinite(t) & np.isfinite(f) & (f > 0)
    t, f = t[ok], f[ok]
    o = np.argsort(t)
    t, f = t[o], f[o]
    if len(t) < 50:
        return None
    gaps = np.flatnonzero(np.diff(t) > 30 / 1440)
    seg = np.zeros(len(t), int)
    for g in gaps:
        seg[g + 1:] += 1
    # drop the settling ramp at the start of every exposure segment
    keep = np.ones(len(t), bool)
    for s in np.unique(seg):
        m = seg == s
        keep &= ~(m & (t < t[m].min() + JWST_SETTLE_D))
    t, f, seg = t[keep], f[keep], seg[keep]
    for s in np.unique(seg):
        f[seg == s] /= np.median(f[seg == s])
    # 5-sigma clip of single outliers against a running median
    from scipy.ndimage import median_filter
    r = f - median_filter(f, 9, mode="nearest")
    sig = multi._p2p_sigma(f)
    k = np.abs(r) < 5 * sig
    t, f, seg = t[k], f[k], seg[k]
    sig = multi._p2p_sigma(f)
    ramp = np.zeros((len(t), 0))
    cols = []
    for s in np.unique(seg):
        m = seg == s
        c = np.where(m, np.exp(-(t - t[m].min()) / 0.01), 0.0)
        cols.append(c)
    extra = np.array(cols).T if cols else ramp
    return dict(t=t, f=f, e=np.full(len(t), sig), extra=extra, seg=seg,
                cad_s=float(np.median(np.diff(t)) * 86400))


def basis(v):
    """Systematics design matrix: per segment offset, slope, curvature; plus the instrument's extra columns."""
    t, seg = v["t"], v["seg"]
    cols = []
    for s in np.unique(seg):
        m = (seg == s).astype(float)
        dt = (t - t[seg == s].mean()) * m
        span = max(np.ptp(t[seg == s]), 1e-3)
        cols += [m, dt / span, (dt / span) ** 2]
    B = np.column_stack(cols + ([v["extra"]] if v["extra"].shape[1] else []))
    return B


# ------------------------------------------------------------------------------------------- fit

def _solve(B, G, y, w):
    """Weighted LS of y = B c - delta G for every row of G; returns chi2 and the solutions."""
    X = np.column_stack([B, -G])
    sw = np.sqrt(w)
    sol, *_ = np.linalg.lstsq(X * sw[:, None], y * sw, rcond=None)
    if sol[-1] < 0 or sol[-1] > 1:
        sol[-1] = np.clip(sol[-1], 0, 1)
        sol[:-1] = np.linalg.lstsq(B * sw[:, None], (y + G*sol[-1])*sw, rcond=None)[0]
    r = y - X @ sol
    return float(np.sum(w * r * r)), sol


def beta_factor(r, e, t, scale_d):
    """Red-noise factor: binned residual rms over the white-noise expectation, averaged over bin sizes from
    half to twice scale_d (Winn et al. 2008)."""
    out = []
    for bs in np.array([0.5, 1, 1.5, 2]) * scale_d:
        k = np.floor((t - t.min()) / bs).astype(int)
        n = np.bincount(k)
        good = n >= 3
        if good.sum() < 4:
            continue
        mb = np.bincount(k, weights=r)[good] / n[good]
        expect = np.median(e) / np.sqrt(np.mean(n[good])) * np.sqrt(good.sum() / max(good.sum() - 1, 1))
        out.append(np.std(mb) / expect)
    return float(max(1.0, np.mean(out))) if out else 1.0


def fit_visit(v, tmpl, g, Tc0, search_half, clip=True, s_bounds=(0.5, 2.0)):
    """Fit one visit; with clip, a first fit flags > 5-sigma outliers (robust sigma of its residuals), which are
    removed before the final fit (CHEOPS has rare points tens of thousands of ppm off: cosmic rays, glints)."""
    if clip:
        r0 = fit_visit(v, tmpl, g, Tc0, search_half, clip=False, s_bounds=s_bounds)
        if r0 is None:
            return None
        # a transit without its ingress or its egress cannot tell its mid-time from its duration (LHS 1140 b: a JWST
        # transit without egress squeezed to 0.50 x the duration and moved by 29 min): hold the duration near 1
        if min(r0[0]["cov_ing"], r0[0]["cov_egr"]) < 0.3 and s_bounds == (0.5, 2.0):
            r1 = fit_visit(v, tmpl, g, Tc0, search_half, clip=True, s_bounds=(0.97, 1.03))
            if r1 is not None:
                r1[0]["partial_fixed_s"] = True
            return r1
        res0 = r0[2]
        sig = 1.4826 * np.median(np.abs(res0 - np.median(res0)))
        keep = np.abs(res0) <= 5 * max(sig, np.finfo(float).eps)
        if keep.sum() < 30:
            return None
        v = {k: (a[keep] if isinstance(a, np.ndarray) and len(a) == len(keep) else a) for k, a in v.items()}
        out = fit_visit(v, tmpl, g, Tc0, search_half, clip=False, s_bounds=s_bounds)
        if out is None:
            return None
        out[0]["n_clipped"] = int((~keep).sum())
        return out[0], out[1], out[2], v
    t, y, e = v["t"], v["f"] - 1, v["e"]
    w = 1 / e**2
    B = basis(v)
    cad = np.full(len(t), v["cad_s"])
    cad_t = min(tmpl.shape, key=lambda c: abs(c - v["cad_s"])) if tmpl.shape else v["cad_s"]
    cad = np.full(len(t), cad_t)
    tcs = np.linspace(-search_half, search_half, max(int(2 * search_half / (g["T14"] / 60)), 41))
    best = (np.inf, 0.0, 1.0)
    for s in [x for x in (0.8, 0.9, 1.0, 1.1, 1.25) if s_bounds[0] <= x <= s_bounds[1]] or [1.0]:
        for tc in tcs:
            G = tmpl((t - Tc0 - tc) / s, cad)
            if G.max() <= 0:
                continue
            c2, sol = _solve(B, G, y, w)
            if sol[-1] > 0 and c2 < best[0]:
                best = (c2, tc, s)
    if not np.isfinite(best[0]):
        return None
    _, tc, s = best

    def resid(x):
        G = tmpl((t - Tc0 - x[0]) / x[1], cad)
        _, sol = _solve(B, G, y, w)
        X = np.column_stack([B, -G])
        return (y - X @ sol) / e

    lo, hi = [-search_half * 1.2, s_bounds[0]], [search_half * 1.2, s_bounds[1]]
    try:
        r = least_squares(resid, np.clip([tc, s], np.array(lo) + 1e-9, np.array(hi) - 1e-9), bounds=(lo, hi),
                          x_scale=[g["T14"] / 100, 0.02], max_nfev=200)
    except ValueError:
        return None
    if not r.success or not np.isfinite(r.fun).all() or np.linalg.matrix_rank(r.jac) < 2:
        return None
    tcb, sb = r.x
    G = tmpl((t - Tc0 - tcb) / sb, cad)
    chi2, sol = _solve(B, G, y, w)
    dof = max(len(t) - B.shape[1] - 3, 1)
    X = np.column_stack([B, -G])
    res = y - X @ sol
    # delta error from the linear solution's covariance
    sw = np.sqrt(w)
    try:
        cov_lin = np.linalg.pinv((X * sw[:, None]).T @ (X * sw[:, None]))
        d_err = float(np.sqrt(max(cov_lin[-1, -1], 0) * max(1.0, chi2 / dof)))
    except np.linalg.LinAlgError:
        d_err = np.nan
    ing = max((g["T14"] - g.get("T23", 0.5 * g["T14"])) / 2, 10 / 1440)
    beta = beta_factor(res, e, t, ing)
    scale = max(1.0, chi2 / dof)
    grid = np.unique(np.r_[np.linspace(lo[0], hi[0], 121), tcb])
    stretches = np.unique(np.r_[np.linspace(*s_bounds, 31), sb])
    surface = np.array([[_solve(B, tmpl((t - Tc0 - x) / s, cad), y, w)[0] for x in grid]
                        for s in stretches])
    if surface.min() < chi2 - scale:
        return None
    tc_err_prof = tr._profile_halfwidth(grid, surface.min(axis=0), tcb, scale)
    s_err_prof = tr._profile_halfwidth(stretches, surface.min(axis=1), sb, scale)
    try:
        J = r.jac
        cov = np.linalg.pinv(J.T @ J) * scale
        tc_err_curv = float(np.sqrt(max(cov[0, 0], 0)))
        s_err = float(np.sqrt(max(cov[1, 1], 0)))
    except np.linalg.LinAlgError:
        tc_err_curv, s_err = np.nan, np.nan
    tc_err = max(tc_err_curv, tc_err_prof) * beta
    Tc = Tc0 + tcb
    cv = tr.coverage(t, Tc, g["T14"] * sb, max(g["T14"], 0.2) + 0.5 * g["T14"], v["cad_s"] / 86400)
    sysm = 1 + B @ sol[:-1]
    at_edge = abs(tcb) > 0.98 * search_half * 1.2 or (s_bounds == (0.5, 2.0) and not 0.52 < sb < 1.95)
    # CHEOPS loses ~40 % of each 98.8-min orbit (Earth occultation, SAA), so a well-timed transit often has only
    # half its in-transit points: ask for a third of the transit, one of ingress / egress and some baseline (the
    # profile errors carry what the gaps cost in timing precision)
    good = bool(sol[-1] > 5 * d_err * beta and cv["cov_in"] >= 0.3 and max(cv["cov_ing"], cv["cov_egr"]) >= 0.3
                and (cv["cov_pre"] >= 0.15 or cv["cov_post"] >= 0.15) and not at_edge and tc_err > 0)
    return dict(Tc=Tc, Tc_err=tc_err, Tc_err_white=max(tc_err_curv, tc_err_prof), s=float(sb), s_err=max(s_err, s_err_prof) * beta,
                delta=float(sol[-1]), delta_err=d_err * beta, chi2_red=chi2 / dof, beta=beta,
                rms_ppm=float(1e6 * np.std(res)), npts=int(len(t)), at_edge=bool(at_edge), good=good,
                cadence_s=v["cad_s"], **cv), sysm, res


# ------------------------------------------------------------------------------------------- per planet

def reference_shape(pid, row):
    """The planet's transit shape (global-fit dict) from its highest-SNR long-baseline instrument in this study,
    else from the reference TESS run, else from the catalog."""
    best = None
    for f in (PROD / search.safe_name(pid)).glob("*/summary.json"):
        if f.parent.name not in ("tess", "kepler", "k2", "corot"):
            continue
        d = json.loads(f.read_text())
        if d.get("status") == "ok" and (best is None or d["g_snr"] > best["g_snr"]):
            best = d | {"src": f.parent.name}
    if best is not None:
        return {k[2:]: best[k] for k in best if k.startswith("g_")} | {"src": best["src"]}
    rs = row.rs if row.rs > 0 else 1.0
    ms = row.ms if row.ms > 0 else rs ** 1.25
    k = np.sqrt(row.depth_ppm * 1e-6) if row.depth_ppm > 0 else row.rp_re / (109.2 * rs)
    aR = semi_major_axis(row.period, ms) / (rs * R_SUN)
    b = 0.3
    u1, u2 = ld_quadratic(row.teff)
    return dict(T0=row.t0, P=row.period, k=k, aR=aR, b=b, u1=u1, u2=u2, T14=tr.t14(row.period, k, aR, b),
                T23=tr.t23(row.period, k, aR, b), depth=k**2, snr=np.nan, src="catalog")


def siblings_mask(t, row, cov):
    """Points within 0.75 T14 (+ 2 sigma) of the predicted transits of the star's other planets."""
    m = np.zeros(len(t), bool)
    same = cov[(np.hypot((cov.ra - row.ra) * np.cos(np.radians(row.dec)), cov.dec - row.dec) * 3600 < 30)
               & (cov.pid != row.pid)]
    for q in same.itertuples():
        cands = [tuple(e) for e in json.loads(q.ephs)]
        # the sibling's own fits in this study are usually far more precise than the catalogs
        for f in (PROD / search.safe_name(q.pid)).glob("*/summary.json"):
            d = json.loads(f.read_text())
            if d.get("status") == "ok" and d.get("g_P") and d.get("g_P_err") and d.get("g_T0_err"):
                cands.append((d["g_P"], d["g_T0"], d["g_P_err"], d["g_T0_err"]))
        eph = multi.best_ephemeris(None, float(np.median(t)), cands)
        if eph is None:
            continue
        dur = q.dur_hr / 24 if q.dur_hr > 0 else 0.1
        sig = multi.predicted_sigma(eph, float(np.median(t)))
        m |= np.abs(tr.phase(t, eph[1], eph[0])) < 0.75 * dur + 2 * min(sig, 0.1)
    return m


def job(pid):
    smp = pd.read_csv(multi.OUT / "sample.csv").set_index("pid")
    cov = pd.read_csv(multi.OUT / "coverage.csv")
    row = smp.loc[pid]
    row = row.copy()
    row["pid"] = pid
    out = []
    g = reference_shape(pid, row)
    for instr, ids_col, use in (("cheops", "cheops_visits", row.use_cheops), ("jwst", "jwst_obs", row.use_jwst)):
        if not use or not isinstance(row[ids_col], str):
            continue
        mf = multi.MDATA / f"manifest_{instr}.csv"
        if not mf.exists():
            continue
        man = pd.read_csv(mf)
        man = man[man.status == "ok"]
        rows, arrs = [], {}
        for vid in row[ids_col].split(";"):
            files = man[man.file_key == vid].path.tolist() if instr == "cheops" else man[man.obs_id == vid].path.tolist()
            for path in files:
                t0 = time.time()
                rec = dict(pid=pid, instr=instr, visit=vid, file=path.split("/")[-1])
                try:
                    v = load_cheops(path) if instr == "cheops" else load_jwst(path)
                    if v is None:
                        rec["status"] = "too_few_points"
                        rows.append(rec)
                        continue
                    sib = siblings_mask(v["t"], row, cov)
                    rec["frac_sibling_masked"] = float(sib.mean())
                    if sib.any():
                        v = {k: (a[~sib] if isinstance(a, np.ndarray) and len(a) == len(sib) else a)
                             for k, a in v.items()}
                    if len(v["t"]) < 30:
                        rec["status"] = "masked_by_siblings"
                        rows.append(rec)
                        continue
                    eph = multi.best_ephemeris(None, float(np.median(v["t"])), [tuple(e) for e in json.loads(row.ephs)])
                    n = np.round((np.median(v["t"]) - g["T0"]) / g["P"])
                    # predicted time: the reference fit's ephemeris unless a catalog one is more precise there
                    Tc_g = g["T0"] + n * g["P"]
                    sig_g = np.hypot(g.get("T0_err", 0.01) or 0.01, n * (g.get("P_err", 1e-5) or 1e-5))
                    sig_c = multi.predicted_sigma(eph, float(np.median(v["t"])))
                    Tc0 = Tc_g if sig_g <= sig_c else eph[1] + np.round((np.median(v["t"]) - eph[1]) / eph[0]) * eph[0]
                    sig_p = min(sig_g, sig_c)
                    # +-4 sigma of the prediction, but at least half a transit or an hour: planets with large TTVs
                    # arrive hours off a linear ephemeris (Kepler-51 d's JWST transit came ~2 h early)
                    half = float(np.clip(max(4 * sig_p, 0.5 * g["T14"], 1 / 24), 10 / 1440, g["T14"] + 0.15))
                    tmpl = tr.Template(g, [float(round(v["cad_s"]))])
                    r = fit_visit(v, tmpl, g, Tc0, half)
                    if r is None:
                        rec["status"] = "fit_failed"
                    else:
                        res, sysm, _, v = r
                        rec.update(status="ok", epoch=int(round((res["Tc"] - g["T0"]) / g["P"])), Tc_pred=Tc0,
                                   sig_pred=sig_p, search_half=half, ref_src=g["src"], **res)
                        key = f"{len(arrs) // 3}"
                        arrs[f"t_{key}"], arrs[f"flat_{key}"], arrs[f"e_{key}"] = v["t"], v["f"] / sysm, v["e"]
                except Exception as e:  # noqa: BLE001
                    rec["status"] = f"error: {type(e).__name__}: {e}"
                    rec["traceback"] = traceback.format_exc()[-800:]
                rec["wall_s"] = time.time() - t0
                rows.append(rec)
        d = PROD / search.safe_name(pid) / instr
        d.mkdir(parents=True, exist_ok=True)
        df = pd.DataFrame(rows)
        df.to_csv(d / "transits.csv", index=False)
        if arrs:
            np.savez(d / "visits.npz", **arrs)
        okr = df[df.get("status", pd.Series(dtype=str)) == "ok"] if len(df) else df
        summ = dict(pid=pid, instr=instr, status="ok" if len(okr) else "no_fit", n_visits=len(df),
                    n_fit=int(len(okr)), n_good=int(okr.good.sum()) if len(okr) else 0, ref_src=g["src"],
                    g_T14=g["T14"], g_P=g["P"], g_k=g["k"])
        (d / "summary.json").write_text(json.dumps(search._jsonable(summ), indent=1, default=str))
        out += rows
    return out


def run(workers=3):
    smp = pd.read_csv(multi.OUT / "sample.csv")
    pids = smp[smp.use_cheops | smp.use_jwst].pid.tolist()
    out = []
    with ProcessPoolExecutor(workers) as ex:
        futs = {ex.submit(job, p): p for p in pids}
        for i, fut in enumerate(as_completed(futs), 1):
            try:
                out += fut.result()
            except Exception as e:  # noqa: BLE001
                out.append(dict(pid=futs[fut], status=f"error: worker {type(e).__name__}: {e}"))
            if i % 50 == 0 or i == len(pids):
                print(f"{i}/{len(pids)}", flush=True)
    df = pd.DataFrame(out)
    df.to_csv(multi.OUT / "visit_fits.csv", index=False)
    print(df.groupby(["instr", "status"]).size().to_string())
    return df


if __name__ == "__main__":
    warnings.filterwarnings("ignore")
    run(int(sys.argv[1]) if len(sys.argv) > 1 else 3)
