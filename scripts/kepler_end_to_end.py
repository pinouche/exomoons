"""End-to-end completeness of the Kepler search (and of TESS with EXOMOONS_RUN=all2, other period bins): synthetic moons injected into real light curves go through the whole
pipeline exactly as a real signal does - search, calibrated signal selection, quick checks, depth checks, then every
Pandora rerun in the screening's order (stopping at the first one that rejects, as rank.vet_all does), the same
flag rules (vet.flags), the outside-the-transit tier, and the stellar-mass fit windows.

Targets: planets drawn evenly across radius and period bins from all analysed planets with room for a moon
(planets with real signals included: a moon around a planet that already fails the screening is a missed moon).
The no-moon control rate is the search itself: 6 of 2,515 analysed planets pass every rejecting test.

Usage: kepler_end_to_end.py select            -> results_kepler/e2e_targets.csv
       kepler_end_to_end.py run WORKERS [redo-screening] [detect-only]  -> results_kepler/e2e_injections.csv
                                                                           (resumable)
detect-only: stop after the detection stage (no screening reruns).
E2E_TAG=x (environment): write e2e_injections_x.csv instead, e.g. to compare a pipeline variant (EXOMOONS_DIL=sector)
with the same injected moons: an injection's seed depends only on its place in the full job list, not on the jobs
already done.
"""
import os
import json
import multiprocessing as mp
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
R_BINS = [(2.0, 3.5), (3.5, 6.0), (6.0, 11.0), (11.0, 25.0)]   # planet radius [R_earth]
P_BINS = [(10, 25), (25, 60), (60, 150), (150, 2000)]           # period [d], Kepler (P >= 10 d sample)
P_BINS_TESS = [(1, 5), (5, 10), (10, 25), (25, 2000)]           # TESS: most planets with room are short-period
PER_CELL = 2
PARTS = ["wide", "aligned", "drop2", "drop1", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp", "wing", "depth"]
INJECTION_KEY = ["pid", "r_moon_re", "a_frac", "seed"]


def screening_rule_version():
    from exomoons.config import GAUNTLET
    if GAUNTLET == "v2":
        from exomoons import gauntlet2
        return gauntlet2.rule_version()
    return GAUNTLET


def completed_injections(old, rule_version, *, parts_mode, redo_screening=False):
    """Keep saved trials that satisfy the requested run. A None mode requests detection only."""
    if old.empty:
        return old
    missing = pd.Series(index=old.index, dtype=object)
    same_rules = old.get("rule_version", missing).eq(rule_version)
    # These outcomes occur before any signal rules apply.
    terminal = old.stage.isin(["geometry", "planet fit"])
    detected = old.stage.eq("detection")
    screened = old.stage.eq("screening") & (not redo_screening)
    if parts_mode is not None:
        detected &= old.get("why", missing).eq("no signal")
        screened &= old.get("parts_mode", missing).eq(parts_mode)
    return old[terminal | (same_rules & (detected | screened))].drop_duplicates(INJECTION_KEY, keep="last")


def select():
    from exomoons.config import MISSION, RESULTS
    r = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    p_bins = P_BINS_TESS if MISSION == "tess" else P_BINS
    ok = r[(r.status == "ok") & r.moon_tests_skipped.isna() & r.get("det_skipped", pd.Series(index=r.index)).isna()
           & r.dlnz.notna() & (r.n_epochs >= 2)].copy()
    rng = np.random.default_rng(2026)
    pick = []
    for lo, hi in R_BINS:
        for plo, phi in p_bins:
            cell = ok[ok.rp_re.between(lo, hi, inclusive="left") & ok.period_cat.between(plo, phi, inclusive="left")].sort_values("pid")
            if len(cell):
                pick += list(rng.choice(cell.pid.to_numpy(), size=min(PER_CELL, len(cell)), replace=False))
    t = ok[ok.pid.isin(pick)][["pid", "tic", "pl_name", "period_cat", "rp_re", "tmag", "n_epochs", "n_planets_star",
                                "dlnz", "n_channels"]]
    t.to_csv(RESULTS / "e2e_targets.csv", index=False)
    print(t.sort_values(["rp_re", "period_cat"]).to_string(index=False))
    return t


def search_row(p, tic, st, g, why):
    """The search's per-planet row as search.analyse_star builds it."""
    from exomoons import search
    from exomoons.config import MISSION
    lcd = st["lcd"]
    row = dict(pid=p.pid, tic=tic, toi=p.toi, pl_name=p.pl_name, disp=p.disp, tmag=p.tmag, period_cat=p.period,
               rp_re=p.rp_re, rs=p.rs, ms=p.ms, teff=p.teff, mp_cat_me=p.mp_me, mp_source=p.mp_source,
               n_planets_star=p.n_planets_star, ecl_lat=p.ecl_lat, priority=search.priority(p),
               n_sectors=int(len(np.unique(lcd.sector))),
               frac_qlp=float(np.mean(lcd.cadence_s > 150)) if MISSION == "tess" else 0.0,
               crowdsap_min=float(np.nanmin(list(lcd.meta["crowdsap"].values()) or [np.nan])), status=why, **st["dil"])
    row.update({f"g_{k}": v for k, v in g.items()})
    return row


def signals(row, cal):
    """rank.calibrate + rank.select for one planet, with the run's calibration."""
    from scipy.stats import chi2
    from exomoons import rank
    n = row.get("n_good") or 0
    c_ttv, c_tdv = cal["c_ttv"], cal["c_tdv"]
    for k, cc, d in [("ttv", c_ttv, 2), ("tdv", c_tdv, 1)]:
        x = row.get(f"chi2_{k}")
        row[f"p_{k}_cal"] = float(chi2.sf(x / cc, n - d)) if x is not None and np.isfinite(x) and n - d > 0 else np.nan
        pj = row.get(f"p_{k}_jk")
        dof = n - d - 1
        stat = row.get(f"chi2_{k}_jk")
        if stat is None and pj is not None and np.isfinite(pj) and dof > 0:
            stat = chi2.isf(pj, dof)
        row[f"p_{k}_jk_cal"] = float(chi2.sf(stat / cc, dof)) if stat is not None and dof > 0 else np.nan
    for col in ["ose_n_ctrl", "ose_z", "ose_fap", "det_candidate", "n_good"]:
        row.setdefault(col, np.nan)
    df = rank.select(pd.DataFrame([row]))
    return df.iloc[0].to_dict()


def physical_bounds(row, rows):
    """rank.add_physical_bounds for one planet, from its per-transit fits in memory."""
    from exomoons.physics import G, M_EARTH, R_SUN
    out = dict(tdv_rms_excess=np.nan, tdv_rms_max_moon=np.nan, ose_amp_max_ppm=np.nan)
    tr = pd.DataFrame(rows or [])
    g = tr[tr.good] if len(tr) and "good" in tr else tr
    if len(g) >= 3:
        w = 1 / g.s_err ** 2
        sbar = np.sum(w * g.s) / np.sum(w)
        var = np.sum(w * (g.s - sbar) ** 2) / np.sum(w)
        out["tdv_rms_excess"] = float(np.sqrt(max(var - np.median(g.s_err ** 2), 0)) / sbar)
    Rs = row["rs"] * R_SUN
    Rp, Mp = row["g_k"] * Rs, row["mp_used_me"] * M_EARTH
    v_tr = 2 * np.pi * row["g_aR"] * Rs / (row["g_P"] * 86400)
    out["tdv_rms_max_moon"] = float(0.5 * np.sqrt(2 * G * Mp / (2.5 * Rp)) / v_tr)
    out["ose_amp_max_ppm"] = float(0.49 * row["g_depth"] * 1e6)
    return out


def job(args):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import inject, search, vet
    from exomoons.config import RESULTS
    from exomoons.physics import M_EARTH
    pid, R, f, seed, ctx, detect_only = args
    t0 = time.time()
    out = dict(pid=pid, r_moon_re=R, a_frac=f, seed=seed, rule_version=screening_rule_version())
    try:
        search._init()
        s = json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())["row"]
        g0 = {k[2:]: v for k, v in s.items() if k.startswith("g_")}
        factor, info = inject.moon_factor(g0, s["rs"], s["ms"], s["mp_used_me"] * M_EARTH, R, f,
                                          np.random.default_rng(seed))
        out.update({k: info[k] for k in ["a_moon_rp", "M_moon_me", "per_moon_d", "moon_depth_ppm"]})
        tic = int(s["tic"])
        st = search.star_setup(tic, inject=factor)
        p = st["pl"][st["pl"].pid == pid].iloc[0]
        g, why = st["fits"][pid]
        if why != "ok":
            out.update(stage="planet fit", why=why)
            return out
        keep, note = search.planet_keep(pid, st)
        res, rows, o, extra = search.analyse_planet(p, g, st["lcd"], keep, note)
        row = search_row(p, tic, st, g, why)
        out.update(inject.recovery_diagnostics(info,res))
        if res.get("det_skipped"):
            raise RuntimeError(res["det_skipped"])
        row.update(res)
        row.update(ctx)                     # catalog context (known TTVs, eccentricity) of the real planet
        row = signals(row, json.loads((RESULTS / "calibration.json").read_text()))
        out.update(dlnz=row.get("dlnz"), det_candidate=row.get("det_candidate"),
                   **{k: bool(row.get(k)) for k in ["sig_pandora", "sig_ttv", "sig_tdv", "sig_ose"]})
        if detect_only and st["dil"].get("dil_applied"):
            out.update(dil_ref=st["dil"]["dil_ref"], dil_rescaled=st["dil"]["dil_rescaled"],
                       dil_dropped=st["dil"]["dil_dropped"])
        if not row.get("n_channels"):
            out.update(stage="detection", why="no signal")
            return out
        if detect_only:
            out.update(stage="detection", why="signal (detect-only run)")
            return out
        c = dict(row=row, extra=extra or {}, st=st, p=p, g=g, why=why, keep=keep, lcd=st["lcd"],
                 trans=pd.DataFrame(rows) if rows else vet._transits("__none__"))
        v = vet.vet_base(pid, c)
        gone = []
        from exomoons.config import GAUNTLET, MISSION
        # JWST: its own reruns (scripts/jwst_rank.py); v2 rule set: gauntlet2's reruns (vet.PANDORA_PARTS)
        parts = vet.pandora_parts() if MISSION == "jwst" or GAUNTLET == "v2" else PARTS
        other = any(row.get(k) for k in ("sig_ttv","sig_tdv","sig_ose"))
        if row.get("sig_pandora") or (row.get("sig_pandora_old") and other):
            v["pandora_checks"] = "run"
            for i, part in enumerate(parts):
                r = vet.vet_pandora_part(pid, part, c)
                v.update(r)
                if (part != "consist" or not other) and vet.part_rejects(part, r):
                    gone = [q for q in parts[i + 1:]]
                    break
        v["pandora_cancelled"] = ",".join(gone)
        m = {**row, **{k: val for k, val in v.items() if k not in ("pid",)}, **physical_bounds(row, rows)}
        m["det_warnings_vet"] = v.get("det_warnings")
        flags, cautions = vet.screen_flags(m)
        out["cautions"] = " ; ".join(cautions)
        # the whole record, so that flag rules can be re-applied later without rerunning (vet.flags(rec, rec))
        out["record"] = json.dumps(search._jsonable({k: val for k, val in m.items()
                                                     if not isinstance(val, (list, dict, np.ndarray))}), default=str)
        out.update(stage="screening", parts_mode="full", flags=" ; ".join(flags), survives=not flags,
                   strong=(not flags) and vet._yes(v.get("cand_wing")),
                   **{k: v.get(k) for k in ["dlnz_aligned", "dlnz_aligned_drop1", "dlnz_drop2", "dlnz_gp", "dlnz_wing",
                                            "cand_wing"]})
    except Exception as e:  # noqa: BLE001
        import traceback
        out.update(stage="error", why=f"{type(e).__name__}: {e}", traceback=traceback.format_exc()[-1500:])
    finally:
        out["minutes"] = (time.time() - t0) / 60
    return out


def run(workers, redo_screening=False, detect_only=False):
    """Redo screening for saved signals while reusing terminal outcomes under matching rules."""
    from exomoons import inject
    from exomoons.config import RESULTS
    from exomoons.physics import M_EARTH, R_EARTH, R_SUN
    rule_version = screening_rule_version()
    t = pd.read_csv(RESULTS / "e2e_targets.csv")
    ranked = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False).set_index("pid")
    tag = os.environ.get("E2E_TAG", "")
    outp = RESULTS / (f"e2e_injections_{tag}.csv" if tag else "e2e_injections.csv")
    old = pd.read_csv(outp) if outp.exists() else pd.DataFrame()
    completed = completed_injections(old, rule_version, parts_mode=None if detect_only else "full",
                                     redo_screening=redo_screening)
    jobs, n_all = [], 0
    plan_path = os.environ.get("E2E_PLAN")
    plan = None
    if plan_path:
        plan = pd.read_csv(plan_path, usecols=["pid", "r_moon_re", "a_frac", "seed"])
        plan = plan.set_index(["pid", "r_moon_re", "a_frac"], verify_integrity=True).seed.to_dict()
    from exomoons.provenance import digest, run_identity
    base = run_identity("kepler_end_to_end.py")
    prior = {tuple(r[k] for k in INJECTION_KEY): r for r in completed.to_dict("records")}
    if not t.pid.is_unique:
        raise ValueError("Duplicate injection targets")
    identities, rows = {}, []
    from exomoons import search
    for pid in t.pid:
        s = json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())["row"]
        g = {k[2:]: v for k, v in s.items() if k.startswith("g_")}
        rp_m = g["k"] * s["rs"] * R_SUN
        R_H = inject.hill_radius(g, s["ms"], s["mp_used_me"] * M_EARTH)
        ctx = {k: ranked.loc[pid, k] for k in ["ttv_flag", "ecc_cat"] if k in ranked.columns}
        ctx = {k: (None if pd.isna(v) else v) for k, v in ctx.items()}
        identities[pid] = digest(base, s, ctx)
        for R in inject.RADII:
            for f in inject.FRACS:
                key = (pid, R, f)
                if plan is not None and key not in plan:
                    continue
                allowed = R * R_EARTH <= 0.7 * rp_m and f * R_H >= 2.5 * rp_m
                if not allowed and plan is None:
                    continue
                seed = plan[key] if plan is not None else 7000 + n_all
                n_all += 1  # the seed is the place in the full list: a resumed or variant run injects the same moon
                saved = prior.get((*key, seed))
                if saved and saved.get("input_hash") == identities[pid]:
                    rows.append(saved)
                    continue
                if not allowed:
                    rows.append(dict(pid=pid, r_moon_re=R, a_frac=f, seed=seed, stage="geometry", rule_version=rule_version,
                                     why="outside the radius or Roche bound with the new planet fit"))
                    continue
                jobs.append((pid, R, f, seed, ctx, detect_only, s["g_P"]))
    if plan is not None and n_all != len(plan):
        raise ValueError("The injection plan contains trials outside the target list or radius/distance grid")
    jobs.sort(key=lambda j: j[6])  # short periods (many transits, slowest) first
    print(f"{len(jobs)} injections on {t.pid.nunique()} planets ({len(rows)} retained)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, j[:6]) for j in jobs]
        for i, fu in enumerate(as_completed(futs), 1):
            result = fu.result()
            rows.append(dict(result, input_hash=identities[result["pid"]]))
            tmp = outp.with_suffix(".tmp")
            pd.DataFrame(rows).to_csv(tmp, index=False)
            tmp.replace(outp)
            if i % 10 == 0 or i == len(futs):
                print(f"{i}/{len(futs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    if not jobs and (rows or len(old)):
        tmp = outp.with_suffix(".tmp")
        (pd.DataFrame(rows) if rows else completed.iloc[:0]).to_csv(tmp, index=False)
        tmp.replace(outp)
    print("done", flush=True)


if __name__ == "__main__":
    if sys.argv[1] == "select":
        select()
    else:
        opts = set(sys.argv[3:])
        run(int(sys.argv[2]), redo_screening="redo-screening" in opts, detect_only="detect-only" in opts)
