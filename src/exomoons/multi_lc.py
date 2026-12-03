"""Per-instrument products of the multi-instrument study for the instruments with long light curves (Kepler, K2,
TESS, CoRoT): the search's own steps (first pass, ephemeris fit on the instrument's data, Pandora's detrending,
per-transit fits, moon-wing stack) run on each instrument separately, with the planet's ephemeris chosen for that
instrument's epoch.

Run under EXOMOONS_RUN=kepler2 with EXOMOONS_RESULTS_DIR=results_multi (first-pass rule of the final runs,
two transits enough). Pandora's planet+moon vs planet-only test runs only where the reference run of that
instrument did not already run it (all K2 planets; Kepler planets outside the Kepler run's P >= 10 d sample); the
reference runs' numbers are used otherwise (same code, data and seed).

    python -m exomoons.multi_lc WORKERS [instr ...]
Products: results_multi/products/<planet>/<instrument>/{summary.json, transits.csv, stack.npz}
"""
import json
import sys
import time
import traceback
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

from . import multi, ose, search, transit as tr, ttv
from .config import DATA, ROOT
from .physics import M_EARTH, R_SUN, mass_from_radius

PROD = multi.OUT / "products"
INSTR = {
    "tess": dict(manifest=[ROOT / "results_all2_rerun" / "lightcurve_manifest.csv"], star="tic", t_ref=2700.0,
                 ref=ROOT / "results_all2_rerun", ref_key="pid_tess_catalog"),
    "kepler": dict(manifest=[DATA / "manifest_kepler.csv", multi.MDATA / "manifest_kepler_extra.csv"], star="kic",
                   t_ref=-1267.0, ref=ROOT / "results_kepler2", ref_key="pid_kepler_catalog"),
    "corot": dict(manifest=[DATA / "manifest_corot.csv"], star="corot_id", t_ref=-1850.0, ref=ROOT / "results_corot",
                  ref_key="pid_corot_catalog"),
    "k2": dict(manifest=[multi.MDATA / "manifest_k2sff_lc.csv"], star="epic", t_ref=550.0, ref=None, ref_key=None),
    # the second K2 reduction: a product check like the Kepler run's SAP rerun
    "k2e": dict(manifest=[multi.MDATA / "manifest_everest_lc.csv"], star="epic", t_ref=550.0, ref=None, ref_key=None),
}
N_TAU = 16
_C = {}
MIN_WIN_PTS_LONG = 15  # global-fit points near transit for long-cadence data (search.fit_planet asks for 30)


def fit_planet_multi(p, t, flat0, sig0, cad, ok0, span, dur):
    """search.fit_planet with a lower point minimum for long-cadence light curves. The search needs 30 points within
    1.5 T14 of the transits: right for TESS's 2-min cadence, but two short transits at Kepler / K2's 29.4 min hold
    ~11 points each (K2-18 b's two K2 transits were 'no_transit_data'). Installed in this study's workers only."""
    from .physics import ld_quadratic
    P, T0 = p.period, p.t0
    Tref0 = T0 + np.round((np.median(t) - T0) / P) * P
    sp = p.sigma_t_pred_hr / 24 if np.isfinite(p.sigma_t_pred_hr) else 0.1
    half = min(max(3 * sp, dur, 2 / 24), 0.5 * P)
    min_pts = MIN_WIN_PTS_LONG if np.median(cad) >= 600 else 30
    near = ok0 & (np.abs(tr.phase(t, Tref0, P)) < half + 1.5 * dur)
    if near.sum() < min_pts:
        return None, "no_transit_data"
    w = 1 / sig0**2
    Tref, Pb, _ = tr.box_search(t[near], flat0[near], w[near], P, Tref0, dur, half, p.period_err, span)
    win = ok0 & (np.abs(tr.phase(t, Tref, Pb)) < max(1.5 * dur, 0.5 * dur + 0.1))
    if win.sum() < min_pts:
        return None, "no_transit_data"
    k0 = np.sqrt(p.depth_ppm * 1e-6) if np.isfinite(p.depth_ppm) and p.depth_ppm > 0 else p.rp_re / (109.2 * p.rs)
    g = tr.fit_global(t[win], flat0[win], sig0[win], cad[win], Tref, Pb, k0, dur, ld_quadratic(p.teff))
    if g is None:
        return None, "fit_failed"
    if g["snr"] < search.MIN_SNR:
        return g, "low_snr"
    strong_clean = g["snr"] >= 15 and g["b"] < 1 - g["k"] and g["k"] < 0.3
    if not 0.33 < g["T14"] / dur < 3 and not strong_clean:
        return g, "duration_mismatch"
    return g, "ok"


search.fit_planet = fit_planet_multi  # search.first_pass looks the name up at call time


def k2_manifests():
    m = pd.read_csv(multi.MDATA / "manifest_k2.csv")
    m = m[m.status == "ok"]
    for prod, name in [("K2SFF", "manifest_k2sff_lc.csv"), ("EVEREST", "manifest_everest_lc.csv")]:
        x = m[m["product"] == prod]
        pd.DataFrame(dict(tic=x.epic, sector=x.campaign, product=prod, path=x.path, status="ok")).to_csv(
            multi.MDATA / name, index=False)


def planets_for(instr):
    """The search's planet table for one instrument: every catalog planet on the instrument's stars (so that
    siblings are masked), star id in 'tic', the ephemeris most precise at the instrument's epoch."""
    cfg = INSTR[instr]
    cov = pd.read_csv(multi.OUT / "coverage.csv")
    cov = cov[cov[cfg["star"]].notna()].copy()
    rows = []
    for p in cov.itertuples():
        cands = [tuple(e) for e in json.loads(p.ephs)]
        P, T0, Pe, Te = multi.best_ephemeris(None, cfg["t_ref"], cands)
        rows.append(dict(P=P, T0=T0, Pe=Pe, Te=Te,
                         sig=multi.predicted_sigma((P, T0, Pe, Te), cfg["t_ref"])))
    e = pd.DataFrame(rows, index=cov.index)
    rs = cov.rs.where(cov.rs > 0, 1.0)
    ms = cov.ms.where(cov.ms > 0, np.clip(rs, 0.1, 3) ** 1.25)
    rp = cov.rp_re.where(cov.rp_re > 0, np.sqrt(cov.depth_ppm.clip(lower=0) * 1e-6) * rs * 109.2)
    mp = cov.mp_me.where(cov.mp_me > 0, pd.Series(mass_from_radius(rp), index=cov.index))
    out = pd.DataFrame(dict(
        pid=cov.pid, tic=cov[cfg["star"]].astype(np.int64), toi=cov.toi, pl_name=cov.pl_name.fillna(""),
        disp=cov.disp, tmag=cov.tmag.fillna(12.0), period=e.P, period_err=e.Pe, t0=e.T0, t0_err=e.Te,
        dur_hr=cov.dur_hr, depth_ppm=cov.depth_ppm, rp_re=rp, mp_me=mp,
        mp_source=cov.mp_source.fillna("Chen&Kipping2017"), rs=rs, ms=ms, teff=cov.teff, logg=cov.logg,
        ra=cov.ra, dec=cov.dec, toi_sectors="", controversial=0, sigma_t_pred_hr=24 * e.sig, ecl_lat=np.nan))
    out["n_planets_star"] = out.groupby("tic").pid.transform("count")
    return out.reset_index(drop=True)


def manifest_for(instr):
    ms = []
    for f in INSTR[instr]["manifest"]:
        if f.exists():
            m = pd.read_csv(f)
            ms.append(m[m.status == "ok"] if "status" in m else m)
    return pd.concat(ms, ignore_index=True)


def _use(instr):
    """Point the search module at one instrument's planets and light curves (per worker, cached)."""
    if instr not in _C:
        _C[instr] = (planets_for(instr), manifest_for(instr))
    search._G["planets"], search._G["manifest"] = _C[instr]


# ------------------------------------------------------------------------------------------- stacks

def ose_profile(x, r, w, half_dur, taus):
    """Least-squares moon-dip amplitude (with a free baseline) and its error at every tau."""
    Sw, Swr = w.sum(), (w * r).sum()
    A, sA = np.full(len(taus), np.nan), np.full(len(taus), np.nan)
    for i, tau in enumerate(taus):
        S = ose.arcsine_profile(x, tau, half_dur)
        SwS, SwSS, SwSr = (w * S).sum(), (w * S * S).sum(), (w * S * r).sum()
        det = Sw * SwSS - SwS**2
        if det > 0 and SwSS > 0:
            A[i], sA[i] = (SwS * Swr - Sw * SwSr) / det, np.sqrt(Sw / det)
    return A, sA


def stack_products(ta, fa, w, centres, P, T14, taus, cad_d):
    """Amplitude profiles A(tau) +- sA(tau) of the moon-wing stack around the transits, and the same for control
    stacks shifted to transit-free times (rows of A_ctrl / sA_ctrl). The multi-instrument stage combines these
    across instruments on the common tau grid."""
    hd = 0.5 * T14
    x_max = taus.max() + hd + max(0.5 * T14, 0.1)
    ok = np.isfinite(fa) & (w > 0)
    x_excl = hd + 2 * np.broadcast_to(cad_d, ta.shape)[ok]
    t, f, ww = ta[ok], fa[ok], w[ok]
    x, r, wx = ose._gather(t, f, ww, centres, x_excl, x_max)
    if len(x) < 30:
        return None
    A, sA = ose_profile(x, r, wx, hd, taus)
    wsum = wx.sum()
    shifts = np.arange(2 * x_max, 0.5 * P, 0.5 * x_max)
    shifts = np.concatenate([shifts, -shifts])
    Ac, sAc, used = [], [], []
    for d in shifts:
        xc, rc, wc = ose._gather(t, f, ww, centres + d, x_excl, x_max)
        if len(xc) < 30 or wc.sum() < 0.5 * wsum:
            continue
        a, s = ose_profile(xc, rc, wc, hd, taus)
        Ac.append(a)
        sAc.append(s)
        used.append(d)
    # binned stack for figures (transit included)
    xb, rb, wb = ose._gather(t, f, ww, centres, -1.0, x_max)
    edges = np.linspace(-x_max, x_max, 81)
    idx = np.digitize(xb, edges) - 1
    g = (idx >= 0) & (idx < 80)
    sw = np.bincount(idx[g], weights=wb[g], minlength=80)
    swr = np.bincount(idx[g], weights=(wb * rb)[g], minlength=80)
    with np.errstate(invalid="ignore", divide="ignore"):
        prof = dict(px=0.5 * (edges[1:] + edges[:-1]), pr=swr / sw, perr=1 / np.sqrt(sw))
    return dict(taus=taus, A=A, sA=sA, A_ctrl=np.array(Ac).reshape(-1, len(taus)),
                sA_ctrl=np.array(sAc).reshape(-1, len(taus)), shifts=np.array(used), x_max=x_max, n_pts=len(x),
                **prof)


def tau_grid(tau_min_phys, tau_max):
    """The common tau grid of a planet: from the Roche distance to the Hill-stable limit (in days of planet
    motion). Each instrument uses the part above twice its cadence."""
    return np.geomspace(tau_min_phys, tau_max, N_TAU)


# ------------------------------------------------------------------------------------------- per planet

def analyse_planet(p, g, lcd, keep, note, run_pandora, seed=1):
    import pandoramoon as pandora
    t, flux, cad, sector = lcd.time[keep], lcd.flux[keep], lcd.cadence_s[keep], lcd.sector[keep]
    out = dict(status="ok")
    priors, Mp, T0ref = search.planet_priors(p, g, t)
    out["mp_used_me"] = Mp / M_EARTH
    a_ratio, tH, tau_max, tau_roche = search.moon_room(p, g, Mp)
    cad_d = float(np.median(cad)) / 86400
    room = tau_max > 1.5 * tau_roche
    out.update(t_hill_d=tH, tau_max_d=tau_max, tau_roche_d=tau_roche, room=bool(room), cad_d=cad_d,
               t_first=float(t.min()), t_last=float(t.max()))
    with warnings.catch_warnings():
        warnings.simplefilter("ignore")
        lcp = pandora.prepare_lightcurve(t, flux, t0=T0ref, period=g["P"], duration=g["T14"], priors=priors,
                                         **search.prep_kw_for(p, g, priors))
    if len(lcp["time_all"]) != len(t):
        raise RuntimeError("prepare_lightcurve changed the time array")
    out.update(beta=lcp["beta"], sigma_ppm=1e6 * lcp["sigma"], fit_halfwidth_d=lcp["settings"]["fit_halfwidth"],
               n_cadences=int(len(np.unique(cad))))
    tw, fw, ew = lcp["time"], lcp["flux"], search.window_errors(lcp, cad, sector)
    cad_win = cad[lcp["in_window"]]
    intr = np.abs(tr.phase(tw, g["T0"], g["P"])) < 0.5 * g["T14"]
    epochs = np.unique(np.round((tw[intr] - g["T0"]) / g["P"]).astype(int))
    out["n_epochs"] = int(len(epochs))
    half_pt = min(0.5 * g["T14"] + max(g["T14"], 0.2), lcp["settings"]["fit_halfwidth"])
    rows = tr.fit_all_transits(tw, fw, ew, cad_win, g, epochs, half_pt)
    for r in rows:  # the instrument group of each transit (sector / quarter / campaign / run)
        m = np.abs(tw - r["Tc_pred"]) < half_pt
        r["group"] = int(np.bincount(sector[lcp["in_window"]][m].astype(int)).argmax()) if m.any() else -1
    good = [r for r in rows if r.get("good")]
    out.update(ttv.stats(good))
    stack = None
    if room:
        taus = tau_grid(tau_roche, tau_max)
        ta, fa = lcp["time_all"], lcp["flat"]
        cdays = cad / 86400
        in_tr = np.abs(tr.phase(ta, g["T0"], g["P"])) < 0.5 * g["T14"] + 2 * cdays
        sig = search.sector_sigma(sector, fa, in_tr)
        w = np.where(np.isfinite(sig) & (sig > 0), 1 / (sig * lcp["beta"]) ** 2, 0)
        pred = {r["epoch"]: g["T0"] + r["epoch"] * g["P"] for r in rows}
        centres = np.array([r["Tc"] if r.get("good") else pred[r["epoch"]] for r in rows])
        if len(centres):
            stack = stack_products(ta, fa, w, centres, g["P"], g["T14"], taus, cdays)
            # usable taus: the moon must move by more than two cadences
            if stack is not None:
                stack["tau_ok"] = taus > 2 * cad_d
    if run_pandora and room and len(epochs) >= 2:
        like = search.planet_likelihood(lcp, cad, sector, g["P"])
        try:
            det = pandora.detect(like, priors, recall=0.95, threads=1, seed=seed)
            jk = det["jackknife"]
            out.update(dlnz=det["dlnz"], dlnz_err=det["dlnz_err"], det_candidate=det["candidate"],
                       jk_passed=jk["passed"], jk_top_share=jk["top_share"], pandora_source="multi")
            for k, v in det["moon"].items():
                out[f"moon_{k.replace('/', '_over_')}_med"] = v[0]
            out["det_best"] = det["best"]
        except (IndexError, RuntimeError, ValueError) as e:
            out["det_skipped"] = f"{type(e).__name__}: {str(e)[:80]}"
    win = dict(t=tw, f=fw, e=ew, cad=cad_win, sector=sector[lcp["in_window"]], beta=lcp["beta"])
    return out, rows, stack, win


def reference_pandora(instr, p_row):
    """The reference run's Pandora numbers for this planet, if that run searched it."""
    cfg = INSTR[instr]
    if cfg["ref"] is None or not isinstance(p_row.get(cfg["ref_key"]), str):
        return None
    f = cfg["ref"] / "search" / search.safe_name(p_row[cfg["ref_key"]]) / "summary.json"
    if not f.exists():
        return None
    s = json.loads(f.read_text())
    row = s["row"]
    if row.get("dlnz") is None or not np.isfinite(row.get("dlnz", np.nan)):
        return dict(pandora_source="reference", ref_status=row.get("status"),
                    det_skipped=row.get("det_skipped") or row.get("moon_tests_skipped"))
    out = dict(pandora_source="reference", dlnz=row["dlnz"], dlnz_err=row.get("dlnz_err"),
               det_candidate=row.get("det_candidate"), jk_passed=row.get("jk_passed"),
               jk_top_share=row.get("jk_top_share"), det_best=s["extra"].get("det_best"))
    for k, v in row.items():
        if k.startswith("moon_") and k.endswith("_med"):
            out[k] = v
    return out


def job(instr, star, pids):
    _use(instr)
    smp = _C.setdefault("sample", pd.read_csv(multi.OUT / "sample.csv").set_index("pid"))
    res = []
    try:
        st = search.star_setup(star)
    except Exception as e:  # noqa: BLE001
        return [dict(pid=pid, instr=instr, star=star, status=f"error: setup {type(e).__name__}: {e}") for pid in pids]
    if st is None:
        return [dict(pid=pid, instr=instr, star=star, status="no_data") for pid in pids]
    for pid in pids:
        t0 = time.time()
        row = dict(pid=pid, instr=instr, star=star, dil_applied=st["dil"].get("dil_applied"))
        g, why = st["fits"].get(pid, (None, "not_fitted"))
        if g is not None:
            row.update({f"g_{k}": v for k, v in g.items()})
        row["status"] = why
        if why == "ok":
            p = st["pl"][st["pl"].pid == pid].iloc[0]
            ref = reference_pandora(instr, smp.loc[pid].to_dict() | {"pid": pid}) if pid in smp.index else None
            keep, note = search.planet_keep(pid, st)
            try:
                out, rows, stack, win = analyse_planet(p, g, st["lcd"], keep, note, run_pandora=ref is None)
                if ref is not None:
                    out.update(ref)
                row.update(out)
                d = PROD / search.safe_name(pid) / instr
                d.mkdir(parents=True, exist_ok=True)
                if rows:
                    pd.DataFrame(rows).to_csv(d / "transits.csv", index=False)
                if stack is not None:
                    np.savez(d / "stack.npz", **stack)
                # Pandora's fit windows (detrended flux and errors), for the cross-instrument predictive tests
                np.savez_compressed(d / "window.npz", **win)
            except Exception as e:  # noqa: BLE001
                row["status"] = f"error: {type(e).__name__}: {e}"
                row["traceback"] = traceback.format_exc()[-1500:]
        row["wall_s"] = time.time() - t0
        d = PROD / search.safe_name(pid) / instr
        d.mkdir(parents=True, exist_ok=True)
        (d / "summary.json").write_text(json.dumps(search._jsonable(row), indent=1, default=str))
        res.append({k: v for k, v in row.items() if k not in ("det_best", "traceback")})
    return res


def plan(instrs):
    smp = pd.read_csv(multi.OUT / "sample.csv")
    jobs = []
    for instr in instrs:
        cfg = INSTR[instr]
        flag = "use_k2" if instr in ("k2", "k2e") else f"use_{instr}"
        sub = smp[smp[flag] & smp[cfg["star"]].notna()]
        for star, grp in sub.groupby(cfg["star"]):
            done = [pid for pid in grp.pid if (PROD / search.safe_name(pid) / instr / "summary.json").exists()]
            todo = [pid for pid in grp.pid if pid not in done]
            if todo:
                jobs.append((instr, int(star), todo))
    return jobs


def _init():
    import os
    for v in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"]:
        os.environ[v] = "1"
    warnings.filterwarnings("ignore")


def run(workers=3, instrs=("k2", "kepler", "corot", "tess", "k2e")):
    if "k2" in instrs or "k2e" in instrs:
        k2_manifests()
    jobs = plan(instrs)
    # stars with many planets / long light curves first
    print(f"{len(jobs)} (instrument, star) jobs, {sum(len(j[2]) for j in jobs)} planet-instrument pairs", flush=True)
    out, t0 = [], time.time()
    with ProcessPoolExecutor(workers, initializer=_init) as ex:
        futs = {ex.submit(job, *j): j for j in jobs}
        for i, fut in enumerate(as_completed(futs), 1):
            try:
                out += fut.result()
            except Exception as e:  # noqa: BLE001
                j = futs[fut]
                out += [dict(pid=pid, instr=j[0], star=j[1], status=f"error: worker {type(e).__name__}: {e}")
                        for pid in j[2]]
            if i % 25 == 0 or i == len(jobs):
                print(f"{i}/{len(jobs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    collect()
    return out


def collect():
    rows = []
    for f in PROD.glob("*/*/summary.json"):
        if f.parent.name in INSTR:
            d = json.loads(f.read_text())
            rows.append({k: v for k, v in d.items() if k not in ("det_best", "traceback")})
    df = pd.DataFrame(rows)
    df.to_csv(multi.OUT / "instrument_results.csv", index=False)
    print(df.groupby(["instr", "status"]).size().to_string())
    return df


if __name__ == "__main__":
    w = int(sys.argv[1]) if len(sys.argv) > 1 else 3
    run(w, tuple(sys.argv[2:]) or ("k2", "kepler", "corot", "tess", "k2e"))
