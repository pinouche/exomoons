"""End-to-end injections for the v2 screening (src/exomoons/gauntlet2.py), scored against the current rules on the same
moons. Every injected moon goes through the search, and every one with ln B >= 3 or any signal under either rule set
gets the quick checks, the consistency / static-bump test of the search fit, the old and the new reruns that differ
between the rule sets (aligned, aligned_s, drop2, drop1, cap), then the shared reruns in the screening's order, stopped
at the first shared rerun that rejects (it rejects under both rule sets). The whole record is stored, so both rule sets
(vet.flags and gauntlet2.flags_v2) can be applied later.

Hosts: only planets whose own light curve gives no signal at all (no channel, ln B < 3 without a moon), so that a
rejected injection is a lost moon and not a rejected host artefact (2026-12-02 audit: half the screened injections of
the reference runs sat on hosts that trigger without a moon).

Usage: gauntlet_v2_e2e.py select N_PER_CELL       -> RESULTS/v2/e2e_plan.csv (old clean-host injections + new hosts)
       gauntlet_v2_e2e.py run detect WORKERS [N_MAX]   -> RESULTS/v2/e2e_v2_detect.csv (search + consistency)
       gauntlet_v2_e2e.py run screen WORKERS [N_MAX]   -> RESULTS/v2/e2e_v2.csv (whole screening of the signals)
       gauntlet_v2_e2e.py select-holdout N_PER_CELL   -> RESULTS/v2/holdout/protocol.json
       gauntlet_v2_e2e.py run-holdout detect|screen WORKERS [N_MAX] (resumable, frozen protocol)
"""
import os

# both rule sets are evaluated explicitly here: the search's own signal (rank.select) must stay the current rules'
# (EXOMOONS_GAUNTLET=v2 would make it the v2 one and lose the comparison); spawned workers inherit this
os.environ["EXOMOONS_GAUNTLET"] = "v1"
import json
import multiprocessing as mp
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
V2_ONLY = ["aligned_s", "cap"]
SHARED = ["wide", "depth", "gp", "w3", "w6", "cosine", "sap", "seed3", "seed2"]
OLD_ONLY = ["aligned", "drop2", "drop1"]
NEW_RADII = (2.0, 3.0, 4.0, 6.0)
# EXOMOONS_V2_DIFF=1: stage "screen" runs only the reruns that differ between the rule sets (CPU: the full screening
# took ~40 min per injected moon on the loaded machine); survival is then "survives the tests that differ"
DIFF_ONLY = os.environ.get("EXOMOONS_V2_DIFF", "0") == "1"


def clean_hosts(ranked):
    ok = (ranked.status == "ok") & ranked.moon_tests_skipped.isna() & ranked.dlnz.notna() & (ranked.n_epochs >= 2)
    if "det_skipped" in ranked:
        ok &= ranked.det_skipped.isna()
    return ok & (ranked.n_channels.fillna(0) == 0) & (ranked.dlnz < 3)


def select(n_per_cell, topup=False, holdout=False):
    """the injection plan (e2e_plan.csv). topup: keep the plan and add up to n_per_cell new confirmed clean hosts per
    radius x period cell (the study is on confirmed planets only: gauntlet2.confirmed_pids)"""
    from exomoons import gauntlet2 as g2
    from exomoons import inject, search
    from exomoons.config import MISSION, RESULTS
    from exomoons.physics import M_EARTH, R_EARTH, R_SUN
    from kepler_end_to_end import P_BINS, P_BINS_TESS, R_BINS
    out = RESULTS / "v2"
    out.mkdir(exist_ok=True)
    ranked = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    clean = ranked[clean_hosts(ranked)]
    conf = g2.confirmed_pids()
    p_bins = P_BINS_TESS if MISSION == "tess" else P_BINS
    used = set()
    if holdout:
        from gauntlet_v2_validate import development_hosts

        out /= "holdout"
        if (out / "protocol.json").exists():
            raise FileExistsError(out / "protocol.json")
        excluded = development_hosts(ranked)
        clean = clean[clean.pid.isin(conf) & ~clean.tic.isin(excluded)]
        plan = []
        rng = np.random.default_rng(20261204)
        seed = 100000
        source = "prospective holdout"
    elif topup:
        used = set(pd.read_csv(RESULTS / "e2e_targets.csv").pid)
        prev = pd.read_csv(out / "e2e_plan.csv")
        plan = prev.drop(columns=["confirmed"], errors="ignore").to_dict("records")
        used |= set(prev.pid)
        clean = clean[clean.pid.isin(conf)]
        rng = np.random.default_rng(20261203)
        seed = int(prev.seed.max()) + 1000
        source = "confirmed top-up"
    else:
        used = set(pd.read_csv(RESULTS / "e2e_targets.csv").pid)
        old = pd.read_csv(RESULTS / "e2e_injections.csv")
        old = old[old.pid.isin(set(clean.pid)) & (old.stage != "geometry")]
        plan = [dict(pid=r.pid, r_moon_re=r.r_moon_re, a_frac=r.a_frac, seed=int(r.seed), source="reference")
                for r in old.itertuples()]
        rng = np.random.default_rng(20261202)
        seed = 50000
        source = "new"
    for lo, hi in R_BINS:
        for plo, phi in p_bins:
            cell = clean[clean.rp_re.between(lo, hi, inclusive="left")
                         & clean.period_cat.between(plo, phi, inclusive="left") & ~clean.pid.isin(used)]
            cell = cell.sort_values("pid")
            pick = rng.choice(cell.pid.to_numpy(), size=min(n_per_cell, len(cell)), replace=False) if len(cell) else []
            for pid in pick:
                s = json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())["row"]
                if holdout and int(s["tic"]) != int(cell.loc[cell.pid.eq(pid), "tic"].item()):
                    raise ValueError(f"Ranked and saved stellar light curves differ for {pid}.")
                g = {k[2:]: v for k, v in s.items() if k.startswith("g_")}
                rp_m = g["k"] * s["rs"] * R_SUN
                R_H = inject.hill_radius(g, s["ms"], s["mp_used_me"] * M_EARTH)
                for R in NEW_RADII:
                    for f in inject.FRACS:
                        if R * R_EARTH <= 0.7 * rp_m and f * R_H >= 2.5 * rp_m:
                            plan.append(dict(pid=pid, r_moon_re=R, a_frac=f, seed=seed, source=source))
                        seed += 1
    plan = pd.DataFrame(plan)
    if holdout:
        from gauntlet_v2_validate import host_ids, write_protocol

        if plan.empty:
            raise ValueError("No eligible new stellar light curves for the holdout.")
        plan["tic"] = host_ids(plan, ranked)
        write_protocol(out, plan, excluded)
        print(f"Frozen holdout: {len(plan)} injections on {plan.tic.nunique()} stars ({out / 'protocol.json'})")
        return plan
    plan["confirmed"] = plan.pid.isin(conf)
    plan.to_csv(out / "e2e_plan.csv", index=False)
    print(plan.groupby(["source", "confirmed"]).agg(n=("pid", "size"), hosts=("pid", "nunique")).to_string())
    print(plan[plan.confirmed].groupby("r_moon_re").size().to_string())
    return plan


def _parts_run(pid, c, v, sig_old, sig_new, diff_only=DIFF_ONLY, compare_old=True):
    """The screening reruns, ordered to spend as little CPU as possible without changing either rule set's verdict:
    the v2-only reruns (when v2 sees a Pandora signal), the decisive shared ones (wide, depth, gp; stop when one
    rejects: both rule sets then reject), the old-only ones (when the current rules see a Pandora signal), then, only
    while the signal still survives under at least one rule set, the detrending / seed variants (stop at the first
    that rejects) and the outside-the-transit diagnostic. Returns the reruns not run (vet.flags reads them as
    cancelled)."""
    from exomoons import gauntlet2 as g2
    from exomoons import vet
    allp = V2_ONLY + SHARED + OLD_ONLY + ["wing"]
    if not (sig_old or sig_new):
        return []
    ran = set()
    other = any(vet._yes(c["row"].get(k)) for k in ("sig_ttv", "sig_tdv", "sig_ose"))
    v2_parts = [p for p in V2_ONLY if g2.part_enabled(p)] if sig_new or (sig_old and other) else []
    if diff_only:
        # Differential mode deliberately omits shared fits. V1 and V2 can now
        # disagree on those fits, so this cannot estimate final recovery.
        for part in v2_parts + (OLD_ONLY if sig_old and compare_old else []):
            v.update(g2.run_part(part, c) if part in V2_ONLY else vet.vet_pandora_part(pid, part, c))
            ran.add(part)
        return [p for p in allp if p not in ran]

    def left():
        return [p for p in allp if p not in ran]

    def alive():
        rec = {**c["row"], **v, "pandora_cancelled": ",".join(left())}
        new = (sig_new or (sig_old and other)) and not g2.flags_v2(rec)[0]
        old = compare_old and sig_old and not vet.split_flags(vet.flags(rec, rec, gauntlet="v1"), rec)[0]
        return old or new
    for part in v2_parts:
        v.update(g2.run_part(part, c))
        ran.add(part)
    for part in ["wide", "depth", "gp"]:
        r = vet.vet_pandora_part(pid, part, c)
        v.update(r)
        ran.add(part)
        if vet.part_rejects(part, r, gauntlet="v1") and vet.part_rejects(part, r, gauntlet="v2"):
            return left()
    if sig_old and compare_old:
        for part in OLD_ONLY:
            v.update(vet.vet_pandora_part(pid, part, c))
            ran.add(part)
    if not alive():
        return left()
    for part in [p for p in SHARED if p not in ran]:
        r = vet.vet_pandora_part(pid, part, c)
        v.update(r)
        ran.add(part)
        if vet.part_rejects(part, r, gauntlet="v1") and vet.part_rejects(part, r, gauntlet="v2"):
            return left()
    v.update(vet.vet_pandora_part(pid, "wing", c))
    ran.add("wing")
    return left()


def job(args, protocol=None):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import gauntlet2 as g2
    from exomoons import inject, search, vet
    from exomoons.config import GAUNTLET, RESULTS
    from exomoons.physics import M_EARTH
    from kepler_end_to_end import physical_bounds, search_row, signals
    pid, R, f, seed, ctx, do_screen = args
    diff_only = DIFF_ONLY
    if protocol is not None:
        from gauntlet_v2_validate import apply_protocol, code_version, protocol_version

        apply_protocol(protocol)
        diff_only = protocol["parts_mode"] == "diff"
    rule_version = protocol_version(protocol) if protocol is not None else f"{GAUNTLET}+{g2.rule_version()}"
    t0 = time.time()
    out = dict(pid=pid, r_moon_re=R, a_frac=f, seed=seed, rule_version=rule_version)
    if protocol is not None:
        out["code_version"] = code_version()
    try:
        search._init()
        s = json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())["row"]
        g0 = {k[2:]: v for k, v in s.items() if k.startswith("g_")}
        factor, info = inject.moon_factor(g0, s["rs"], s["ms"], s["mp_used_me"] * M_EARTH, R, f,
                                          np.random.default_rng(seed))
        out.update({k: info[k] for k in ["a_moon_rp", "M_moon_me", "per_moon_d", "moon_depth_ppm"]})
        st = search.star_setup(int(s["tic"]), inject=factor)
        p = st["pl"][st["pl"].pid == pid].iloc[0]
        g, why = st["fits"][pid]
        if why != "ok":
            out.update(stage="planet fit", why=why)
            return out
        keep, note = search.planet_keep(pid, st)
        res, rows, o, extra = search.analyse_planet(p, g, st["lcd"], keep, note)
        row = search_row(p, int(s["tic"]), st, g, why)
        out.update(inject.recovery_diagnostics(info,res))
        if res.get("det_skipped"):
            raise RuntimeError(res["det_skipped"])
        row.update(res)
        row.update(ctx)
        calibration = (protocol["channel_calibration"] if protocol is not None
                       else json.loads((RESULTS / "calibration.json").read_text()))
        row = signals(row, calibration)
        out.update(dlnz=row.get("dlnz"), det_candidate=row.get("det_candidate"),
                   **{k: bool(row.get(k)) for k in ["sig_pandora", "sig_ttv", "sig_tdv", "sig_ose"]})
        c = dict(row=row, extra=extra or {}, st=st, p=p, g=g, why=why, keep=keep, lcd=st["lcd"],
                 trans=pd.DataFrame(rows) if rows else vet._transits("__none__"))
        cons = {}
        if np.isfinite(g2._num(row.get("dlnz"))) and row["dlnz"] >= 3 and (extra or {}).get("det_best"):
            cons = g2.consist_part(c)
            row.update(cons)
        sig_old = bool(row.get("sig_pandora"))
        sig_new = g2.sig_pandora_v2(row)
        other = any(bool(row.get(k)) for k in ["sig_ttv", "sig_tdv", "sig_ose"])
        out.update(sig_pandora_v2=sig_new, cons_verdict=g2.consistency_verdict(row) if cons else None,
                   **{k: val for k, val in cons.items() if k.startswith(("cons_", "bump_", "moon_dchi2"))})
        out["signal_old"], out["signal_v2"] = bool(sig_old or other), bool(sig_new or other)
        if not (sig_old or sig_new or other):
            out.update(stage="detection", why="no signal")
            return out
        if not do_screen:
            out.update(stage="detection", why="signal (stage A: not screened)")
            return out
        v = vet.vet_base(pid, c)
        gone = _parts_run(pid, c, v, sig_old, sig_new, diff_only, compare_old=protocol is None)
        out["parts_mode"] = "diff" if diff_only else "full"
        v["pandora_checks"] = "run" if (sig_old or sig_new) else "no Pandora signal"
        v["pandora_cancelled"] = ",".join(gone)
        m = {**row, **{k: val for k, val in v.items() if k != "pid"}, **physical_bounds(row, rows)}
        m["det_warnings_vet"] = v.get("det_warnings")
        m["sig_pandora_old"] = sig_old
        out["record"] = json.dumps(search._jsonable({k: val for k, val in m.items()
                                                     if not isinstance(val, (list, dict, np.ndarray))}), default=str)
        out["det_best"] = json.dumps(search._jsonable((extra or {}).get("det_best") or {}), default=str)
        new_rej, _ = g2.flags_v2(m, require_complete=not diff_only, differential=diff_only)
        out.update(stage="screening", flags_v2=" ; ".join(new_rej), survives_v2=not new_rej)
        if protocol is None:
            old_rej, _ = vet.screen_flags(m, gauntlet="v1", differential=diff_only) if (sig_old or other) else (["no signal (old rules)"], [])
            out.update(flags_old=" ; ".join(old_rej), survives_old=not old_rej)
    except Exception as e:  # noqa: BLE001
        import traceback
        out.update(stage="error", why=f"{type(e).__name__}: {e}", traceback=traceback.format_exc()[-1500:])
    finally:
        out["minutes"] = (time.time() - t0) / 60
    return out


def run(workers, stage, n_max=None, holdout=False):
    """stage "detect": search + consistency for every planned injection (e2e_v2_detect.csv); "screen": the whole
    screening for those that gave a signal under either rule set (e2e_v2.csv)."""
    from exomoons import search
    from exomoons.config import GAUNTLET, RESULTS
    from exomoons import gauntlet2 as g2
    from kepler_end_to_end import INJECTION_KEY, completed_injections
    if stage not in ("detect", "screen"):
        raise ValueError(f"Unknown injection stage: {stage}")
    out = RESULTS / "v2"
    ranked = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    protocol = code = None
    if holdout:
        from gauntlet_v2_validate import apply_protocol, code_version, protocol_version, read_protocol

        out /= "holdout"
        protocol, plan = read_protocol(out, ranked)
        apply_protocol(protocol)
        rule_version = protocol_version(protocol)
        code = code_version()
        print(f"holdout {rule_version} {code}", flush=True)
    else:
        rule_version = f"{GAUNTLET}+{g2.rule_version()}"
        plan = pd.read_csv(out / "e2e_plan.csv")
        plan = plan[plan.pid.isin(g2.confirmed_pids())]
    if stage == "screen":
        det = pd.read_csv(out / "e2e_v2_detect.csv")
        if det.duplicated(INJECTION_KEY).any():
            raise ValueError("Duplicate stage A trials")
        if holdout and (len(det) != len(plan) or len(plan.merge(det, on=INJECTION_KEY,validate="one_to_one")) != len(plan)):
            raise ValueError("Complete the frozen stage A plan first")
        if holdout and not det.rule_version.eq(rule_version).all():
            raise ValueError("Holdout detection outcomes were generated with different rules.")
        if holdout and not det.get("code_version", pd.Series(np.nan, index=det.index)).eq(code).all():
            raise ValueError("Holdout detection outcomes came from different code: rerun detection first.")
        # stage A's signal_v2 used the thresholds of that moment: take every injection that can be a signal under
        # either rule set; the job decides again with the calibrated thresholds
        other = det.reindex(columns=["sig_ttv", "sig_tdv", "sig_ose"]).eq(True).any(axis=1)
        signal_old = det.get("signal_old", pd.Series(False, index=det.index)).eq(True)
        evidence = det.get("dlnz", pd.Series(np.nan, index=det.index))
        det = det[signal_old | evidence.ge(3) | other]
        plan = plan.merge(det[INJECTION_KEY].drop_duplicates(), on=INJECTION_KEY)
    ranked = ranked.set_index("pid")
    outp = out / ("e2e_v2_detect.csv" if stage == "detect" else "e2e_v2.csv")
    old = pd.read_csv(outp) if outp.exists() else pd.DataFrame()
    if holdout and not old.empty and not old.rule_version.eq(rule_version).all():
        raise ValueError(f"Cannot resume {outp} with a different holdout protocol.")
    if holdout and not old.empty and not old.get("code_version", pd.Series(np.nan, index=old.index)).eq(code).all():
        raise ValueError(f"Cannot resume {outp}: its outcomes came from different code. Archive it and rerun.")
    parts_mode = ("diff" if DIFF_ONLY else "full") if stage == "screen" else None
    if holdout and stage == "screen":
        parts_mode = protocol["parts_mode"]
    from exomoons.provenance import digest, run_identity
    if plan.duplicated(INJECTION_KEY).any():
        raise ValueError("Duplicate injection plan keys")
    base = run_identity("gauntlet_v2_e2e.py","kepler_end_to_end.py")
    hashes = {pid: digest(base, (search.OUT / search.safe_name(pid) / "summary.json").read_text(),
                          ranked.loc[pid].to_dict()) for pid in plan.pid.unique()}
    if not old.empty:
        old = old[old.pid.map(hashes).eq(old.get("input_hash",""))]
    completed = completed_injections(old, rule_version, parts_mode=parts_mode)
    completed = completed.merge(plan[INJECTION_KEY], on=INJECTION_KEY, validate="one_to_one") if len(completed) else completed
    rows = completed.to_dict("records")
    done = set(completed[INJECTION_KEY].itertuples(index=False, name=None)) if len(completed) else set()
    jobs = []
    for r in plan.itertuples():
        if (r.pid, r.r_moon_re, r.a_frac, r.seed) in done:
            continue
        ctx = {k: ranked.loc[r.pid, k] for k in ["ttv_flag", "ecc_cat"] if k in ranked.columns}
        ctx = {k: (None if pd.isna(v) else v) for k, v in ctx.items()}
        summary = json.loads((search.OUT / search.safe_name(r.pid) / "summary.json").read_text())["row"]
        if holdout and int(summary["tic"]) != int(r.tic):
            raise ValueError(f"Saved stellar light curve differs from the frozen plan for {r.pid}.")
        jobs.append(((r.pid, r.r_moon_re, r.a_frac, int(r.seed), ctx, stage == "screen"), summary["g_P"]))
    if os.environ.get("EXOMOONS_V2_ORDER") == "random":  # an unbiased subset when N_MAX cuts the list
        jobs = [jobs[i] for i in np.random.default_rng(20261202).permutation(len(jobs))]
    else:
        jobs.sort(key=lambda j: j[1])  # short periods (many transits, slowest) first
    if n_max:
        jobs = jobs[:n_max]
    print(f"{len(jobs)} injections ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, j[0], protocol) for j in jobs]
        for i, fu in enumerate(as_completed(futs), 1):
            result = fu.result()
            if holdout and (result.get("rule_version"), result.get("code_version")) != (rule_version, code):
                raise ValueError("An injection worker used a different holdout protocol or code.")
            rows.append(dict(result, input_hash=hashes[result["pid"]]))
            tmp = outp.with_suffix(".tmp")
            pd.DataFrame(rows).to_csv(tmp, index=False)
            tmp.replace(outp)
            if i % 10 == 0 or i == len(futs):
                print(f"{i}/{len(futs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    if not jobs and outp.exists():
        tmp = outp.with_suffix(".tmp")
        completed.to_csv(tmp, index=False)
        tmp.replace(outp)
    print("done", flush=True)


if __name__ == "__main__":
    if sys.argv[1] in ("select", "topup", "select-holdout"):
        select(int(sys.argv[2]), topup=sys.argv[1] == "topup", holdout=sys.argv[1] == "select-holdout")
    else:
        run(int(sys.argv[3]), sys.argv[2], int(sys.argv[4]) if len(sys.argv) > 4 else None,
            holdout=sys.argv[1] == "run-holdout")
