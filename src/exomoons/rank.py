"""Calibrate the population statistics, select candidate signals, and vet them."""
import json
import math
import time
from collections import defaultdict
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd
from scipy.optimize import brentq
from scipy.stats import chi2

from . import search, vet
from .config import GAUNTLET, MISSION, RESULTS, RUN

P_TIMING = 1e-3      # TTV / TDV threshold after calibration
P_TIMING_JK = 1e-2   # ... and still significant without the most deviant transit


# reference planets needed to calibrate the timing errors; CoRoT has only 18 (single-planet systems with >= 5 good
# transits and SNR >= 20), and leaving its errors uncalibrated would let red noise through as TTVs. JWST: 9 planets
# with >= 3 timed transits and no known TTVs (calibrate), whose median chi^2 per degree of freedom is ~5
MIN_CAL = {"corot": 10, "jwst": 8}.get(MISSION, 20)


def chi2_scale(x, dof):
    """Scale chi-square to a median CDF of 0.5, with a floor of 1 and at least MIN_CAL valid references."""
    x, dof = np.broadcast_arrays(np.asarray(x, dtype=float), np.asarray(dof, dtype=float))
    ok = np.isfinite(x) & (x >= 0) & np.isfinite(dof) & (dof > 0)
    x, dof = x[ok], dof[ok]
    if len(x) < MIN_CAL:
        return 1.0

    def residual(scale):
        return np.median(chi2.cdf(x / scale, dof)) - 0.5

    if residual(1.0) <= 0:
        return 1.0
    # Search in log space so the bracket can span every representable scale above 1.
    max_scale = float(np.finfo(float).max)
    if residual(max_scale) > 0:
        raise OverflowError("timing chi-square scale exceeds the floating-point range")
    log_max = math.log(max_scale)

    def from_log(log_scale):
        return max_scale if log_scale == log_max else math.exp(log_scale)

    return from_log(brentq(lambda log_scale: residual(from_log(log_scale)), 0.0, log_max))


def calibrate(df):
    ref = df[(df.n_good >= 5) & (df.n_planets_star == 1) & (df.g_snr >= 20)]
    if MISSION == "jwst":
        # one JWST planet has >= 5 timed transits on a single-planet star: the reference is every planet with >= 3
        # timed transits and no known timing variations (NASA Exoplanet Archive ttv_flag), siblings or not
        ref = df[(df.n_good >= 3) & (df.g_snr >= 20) & (df.get("ttv_flag", pd.Series(0, index=df.index)).fillna(0) != 1)]
    c_ttv = chi2_scale(ref.chi2_ttv.to_numpy(), ref.n_good.to_numpy() - 2)
    c_tdv = chi2_scale(ref.chi2_tdv.to_numpy(), ref.n_good.to_numpy() - 1)
    df = df.copy()
    n = df.n_good
    df["p_ttv_cal"] = chi2.sf(df.chi2_ttv / c_ttv, n - 2)
    df["p_tdv_cal"] = chi2.sf(df.chi2_tdv / c_tdv, n - 1)
    for ch, scale, dof in [("ttv", c_ttv, n - 3), ("tdv", c_tdv, n - 2)]:
        # Older search rows stored only a p-value. New rows retain the statistic
        # even when its uncalibrated survival probability underflows.
        statistic = pd.Series(chi2.isf(df[f"p_{ch}_jk"], dof), index=df.index)
        if f"chi2_{ch}_jk" in df:
            statistic = df[f"chi2_{ch}_jk"].combine_first(statistic)
        df[f"p_{ch}_jk_cal"] = chi2.sf(statistic / scale, dof)
    return df, dict(c_ttv=c_ttv, c_tdv=c_tdv, n_ref=len(ref))


def select(df):
    df = df.copy()
    for col in ("ose_n_ctrl", "ose_z", "ose_fap"):  # JWST: no stacking test ran (no transit-free control stretches)
        if col not in df:
            df[col] = np.nan
    analysed = df.status == "ok"
    df["sig_pandora"] = analysed & (df.det_candidate == True)  # noqa: E712 - column has NaN for skipped rows
    # two-transit planets: Pandora's jackknife (without the transit carrying most of the fit) leaves one transit and
    # tests nothing; ln B above the threshold makes them a signal, screened for the "cannot be tested" tier
    if "n_epochs" in df and "dlnz" in df:  # (JWST: also single-transit planets)
        df["sig_pandora"] |= analysed & df.n_epochs.between(1, 2) & (df.dlnz >= 3)
    if GAUNTLET == "v2":  # ln B >= 3 and the evidence consistent across transits, in place of the epoch jackknife
        from . import gauntlet2
        # Retain the v1 signal for vetting when another channel survives the v2 gate.
        df["sig_pandora_old"] = df["sig_pandora"]
        df["sig_pandora"] = analysed & pd.Series([gauntlet2.sig_pandora_v2(r) for r in df.to_dict("records")],
                                                 index=df.index, dtype=bool)
    df["sig_ttv"] = analysed & (df.n_good >= 4) & (df.p_ttv_cal < P_TIMING) & (df.p_ttv_jk_cal < P_TIMING_JK)
    df["sig_tdv"] = analysed & (df.n_good >= 4) & (df.p_tdv_cal < P_TIMING) & (df.p_tdv_jk_cal < P_TIMING_JK)
    df["sig_ose"] = (analysed & (df.ose_n_ctrl >= 19) & (df.ose_z >= 3)
                     & (df.ose_fap <= 1.5 / (df.ose_n_ctrl + 1)))
    df["n_channels"] = df[["sig_pandora", "sig_ttv", "sig_tdv", "sig_ose"]].sum(axis=1)
    return df


def _vet_base(pid):
    try:
        return vet.vet_base(pid)
    except Exception as e:  # noqa: BLE001
        return dict(pid=pid, vet_error=f"{type(e).__name__}: {e}")


def _vet_part(pid, part):
    try:
        return vet.vet_pandora_part(pid, part)
    except Exception as e:  # noqa: BLE001
        return {f"error_{part}": f"{type(e).__name__}: {e}"}


def vet_all(cand, workers=14, rerun_all=RUN in ("all2", "all2_rerun") or MISSION in ("kepler", "corot", "jwst"),
            parts=None):
    """Quick checks for every signal, then the Pandora reruns for the Pandora signals that pass them
    (under v2, either Pandora flag qualifies a selected candidate).
    rerun_all schedules the full physical screening for every such candidate regardless of quick-check flags.

    Each rerun is its own job (largest first, the most often decisive kind first), so no planet's six reruns
    queue up in one worker. Once a rerun rejects a signal, the signal's reruns that have not started yet are
    cancelled and listed in pandora_cancelled; signals already rejected by the quick checks (other than the
    context flags) get pandora_checks = 'skipped ...'."""
    t0 = time.time()
    parts = vet.pandora_parts(parts)
    out = {}
    with ProcessPoolExecutor(workers, initializer=search._init) as ex:
        order = cand.sort_values("n_sectors", ascending=False).pid.tolist()
        futs = {ex.submit(_vet_base, pid): pid for pid in order}
        for i, fut in enumerate(as_completed(futs), 1):
            out[futs[fut]] = {"pid": futs[fut], **fut.result()}
            if i % 50 == 0 or i == len(futs):
                print(f"quick checks {i}/{len(futs)}  {(time.time() - t0) / 60:.1f} min", flush=True)

        rows = add_physical_bounds(cand).set_index("pid", drop=False)
        needs_pandora = cand.sig_pandora.fillna(False).astype(bool)
        other_signal_pids = set()
        if GAUNTLET == "v2":
            if "sig_pandora_old" in cand:
                needs_pandora |= cand.sig_pandora_old.eq(True)
            other = cand.reindex(columns=["sig_ttv", "sig_tdv", "sig_ose"]).eq(True).any(axis=1)
            other_signal_pids = set(cand.pid[other])
        todo = []
        for pid in cand.pid[needs_pandora]:
            row = rows.loc[pid].to_dict()
            pre = [f for f in vet.flags(out[pid], {**row, "sig_pandora": False})
                   if f not in vet.CONTEXT_FLAGS]
            if GAUNTLET == "v2":
                pre, _ = vet.split_flags(pre, row)
            if pre and not rerun_all:
                out[pid]["pandora_checks"] = "skipped (rejected by the quick checks)"
            else:
                out[pid]["pandora_checks"] = "run"
                todo.append(pid)
        cost = cand.set_index("pid").det_cpu_s.fillna(0.0)
        todo.sort(key=lambda q: -cost.get(q, 0.0))
        print(f"Pandora reruns for {len(todo)} signals ({len(todo) * len(parts)} jobs at most)", flush=True)
        futs, mine = {}, defaultdict(list)
        for part in parts:
            for pid in todo:
                f = ex.submit(_vet_part, pid, part)
                futs[f] = (pid, part)
                mine[pid].append((part, f))
        gone, n_run = defaultdict(list), 0
        for fut in as_completed(futs):
            if fut.cancelled():
                continue
            pid, part = futs[fut]
            r = fut.result()
            out[pid].update(r)
            n_run += 1
            # The consistency gate removes only Pandora when a timing or stacking channel is active.
            if (part != "consist" or pid not in other_signal_pids) and vet.part_rejects(part, r):
                for pt, f2 in mine[pid]:
                    # Future.cancel() returns True again for a cancelled future.
                    if not f2.cancelled() and f2.cancel():
                        gone[pid].append(pt)
            if n_run % 50 == 0:
                n_gone = sum(len(x) for x in gone.values())
                print(f"reruns done {n_run}, cancelled {n_gone}, of {len(futs)}  {(time.time() - t0) / 60:.1f} min",
                      flush=True)
    for pid, pts in gone.items():
        out[pid]["pandora_cancelled"] = ",".join(pts)
    print(f"vetting {(time.time() - t0) / 60:.1f} min; {n_run} reruns run, "
          f"{sum(len(x) for x in gone.values())} cancelled", flush=True)
    return pd.DataFrame(list(out.values()))


def add_context(df):
    """Known planet-planet TTVs and orbital eccentricity from the NASA Exoplanet Archive."""
    from .config import CATALOGS
    ctx = pd.read_csv(CATALOGS / "nea_ttv_flag.csv").rename(columns={"pl_orbeccen": "ecc_cat"})
    df = df.drop(columns=[c for c in ["ttv_flag", "ecc_cat"] if c in df], errors="ignore")
    return df.merge(ctx, on="pl_name", how="left")


def run(workers=14):
    df = add_context(pd.read_csv(RESULTS / "search_results.csv", low_memory=False))
    df, cal = calibrate(df)
    if GAUNTLET == "v2":  # a search made before v2: its consistency tests (scripts/gauntlet_v2_real.py consist)
        from . import gauntlet2
        df = gauntlet2.with_consistency(df)
    df = select(df)
    df.to_csv(RESULTS / "search_results_ranked.csv", index=False)
    (RESULTS / "calibration.json").write_text(json.dumps(cal, indent=1))
    cand = df[df.n_channels > 0].sort_values(["n_channels", "dlnz"], ascending=False)
    print(f"calibration {cal}; {len(cand)} planets with >= 1 signal", flush=True)
    vet.VET.mkdir(parents=True, exist_ok=True)
    v = vet_all(cand, workers)
    v.to_csv(RESULTS / "vetting_raw.csv", index=False)  # saved before any post-processing
    return combine(cand, v)


def add_physical_bounds(m):
    """Largest duration variation and stacked wing depth a moon could produce, next to the observed ones.

    TDV: a moon moves the planet around the barycentre at v_moon * q / (1 + q); the transit duration
    changes by that fraction of the planet's transit speed. Use the peak velocity at q=1 and 2.5 nominal planet
    radii for circular velocity TDV. This neglects impact parameter changes.
    Stacking uses a nominal radius ratio of 0.7 and equal surface brightness.
    """
    from .physics import G, M_EARTH, R_SUN
    rows = []
    for r in m.itertuples():
        out = dict(pid=r.pid, tdv_rms_excess=np.nan, tdv_rms_max_moon=np.nan, ose_amp_max_ppm=np.nan)
        try:
            tr = pd.read_csv(search.OUT / search.safe_name(r.pid) / "transits.csv")
            g = tr[tr.good]
            if len(g) >= 3:
                w = 1 / g.s_err**2
                sbar = np.sum(w * g.s) / np.sum(w)
                var = np.sum(w * (g.s - sbar) ** 2) / np.sum(w)
                out["tdv_rms_excess"] = float(np.sqrt(max(var - np.median(g.s_err**2), 0)) / sbar)
            Rs = r.rs * R_SUN
            Rp, Mp = r.g_k * Rs, r.mp_used_me * M_EARTH
            v_tr = 2 * np.pi * r.g_aR * Rs / (r.g_P * 86400)
            out["tdv_rms_max_moon"] = float(0.5 * np.sqrt(2 * G * Mp / (2.5 * Rp)) / v_tr)
            out["ose_amp_max_ppm"] = float(0.49 * r.g_depth * 1e6)
        except (OSError, AttributeError, ValueError, TypeError):
            pass
        rows.append(out)
    return m.drop(columns=[c for c in ["tdv_rms_excess", "tdv_rms_max_moon", "ose_amp_max_ppm"] if c in m],
                  errors="ignore").merge(pd.DataFrame(rows), on="pid", how="left")


def combine(cand=None, v=None, out_name="candidates.csv"):
    """Merge signals with vetting results and apply the flags (rerunnable from saved files)."""
    if cand is None:
        df = pd.read_csv(RESULTS / "search_results_ranked.csv")
        cand = df[df.n_channels > 0].sort_values(["n_channels", "dlnz"], ascending=False)
    if v is None:
        v = pd.read_csv(RESULTS / "vetting_raw.csv")
    m = cand.merge(v, on="pid", how="left", suffixes=("", "_vet"), validate="one_to_one", indicator=True)
    missing = m.pop("_merge").eq("left_only")
    if missing.any():
        m.loc[missing, "vet_error"] = "missing vetting record"
    m = add_physical_bounds(m)
    recs = m.to_dict("records")
    split = [vet.screen_flags(r) for r in recs]  # vetting and search fields share one row
    m["flags"] = [" ; ".join(rej) for rej, _ in split]
    m["cautions"] = [" ; ".join(cau) for _, cau in split]
    m["survives"] = m["flags"].eq("")
    # "cannot be tested": every rejecting flag only says the signal cannot be tested (two-transit planets)
    m["untestable"] = m["flags"].map(lambda fl: bool(fl) and all(x.startswith(vet.UNTESTABLE) for x in fl.split(" ; ")))
    # second tier: the moon's own transits are seen beside the planet's (outside-the-transit test passed).
    # On Kepler injections this test keeps ~60 % of recovered moons (most moons >= 3 R_earth beyond 0.1 Hill
    # radii, none of the 1 R_earth moons found through the planet's wobble), so it ranks, it does not reject.
    wing = m["cand_wing"] if "cand_wing" in m else pd.Series(False, index=m.index)
    m["strong"] = m["survives"] & wing.map(lambda x: vet._yes(x))
    m.to_csv(RESULTS / out_name, index=False)
    print(f"{len(m)} planets with signals; survivors: {int(m['survives'].sum())}, of which with the moon's own "
          f"transits outside the planet's: {int(m['strong'].sum())}", flush=True)
    return m


if __name__ == "__main__":
    run()


def finalize(threads=14, max_fits=10):
    """Full Pandora fits and the pixel-level check for candidates that survived vetting."""
    import pandas as pd

    from . import tpf
    m = pd.read_csv(RESULTS / "candidates.csv")
    surv = m[m.survives].copy()
    if len(surv) > max_fits:  # keep the moon-specific channels first
        surv = surv.sort_values(["sig_pandora", "sig_ose", "dlnz"], ascending=False).head(max_fits)
    out = []
    for r in surv.itertuples():
        t0 = time.time()
        res = dict(pid=r.pid)
        try:
            res.update(vet.full_fit(r.pid, threads=threads))
        except Exception as e:  # noqa: BLE001
            res["full_fit_error"] = f"{type(e).__name__}: {e}"
        try:
            paths = tpf.fetch(int(r.tic))
            trans = pd.read_csv(search.OUT / search.safe_name(r.pid) / "transits.csv")
            centres = trans["Tc"].where(trans["good"], trans["Tc_pred"]).to_numpy()
            res.update(tpf.difference_offset(paths, centres, r.g_T14))
        except Exception as e:  # noqa: BLE001
            res["tpf_error"] = f"{type(e).__name__}: {e}"
        res["minutes"] = (time.time() - t0) / 60
        print(res, flush=True)
        out.append(res)
    f = pd.DataFrame(out)
    f.to_csv(RESULTS / "full_fits.csv", index=False)
    return f
