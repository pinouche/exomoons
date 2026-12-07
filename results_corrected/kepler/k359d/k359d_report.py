"""Kepler-359 d (KOI-2092.03): the full screening scored under every rule set.

The case set full_k359d runs every Pandora rerun (screen3.ALL_PARTS) from scratch with the frozen code and no early
stop. This script loads that record and reports, under each rule set (v1, hybrid, frozen v2dec, union, and "all_on",
v2 as built with every gauntlet switch enabled):
  - each rerun's ln B, its seed runs and its test outcome
  - the v2 gauntlet statistics of the first-look fit, the aligned_s fit and the cap fit, against the frozen Kepler
    thresholds
  - the verdict, compared with the frozen screen's record (real|KOI-2092.03, early-stopped, v1 reruns reused)

Run from the repository root:
    results_corrected/run.sh kepler results_corrected/kepler/k359d/k359d_report.py
Writes results_corrected/kepler/k359d/report.json.
"""
import json
import math
import sys
from pathlib import Path

import numpy as np
from scipy.stats import chi2

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parents[1] / "code" / "scripts"))
from c3_cases import case_dir, get_rules  # noqa: E402

from exomoons import gauntlet2 as g2  # noqa: E402
from exomoons import screen3  # noqa: E402

PID = "KOI-2092.03"
NEW = dict(case_id=f"full|{PID}", kind="real", pid=PID)
OLD = dict(case_id=f"real|{PID}", kind="real", pid=PID)


def num(x):
    try:
        x = float(x)
    except (TypeError, ValueError):
        return None
    return x if math.isfinite(x) else None


def rule_sets():
    frozen = get_rules()
    cal = frozen.calibration
    out = {name: screen3.preset(name, calibration=cal) for name in ("v1", "hybrid", "union")}
    out["v2dec"] = frozen
    out["all_on"] = screen3.Rules(
        "all_on", "gate", gate=dict(z=True, group=True, epoch=True),
        parts={**screen3.SHARED, **screen3.OLD_ONLY, "aligned_s": "required", "cap": "required"},
        aligned_s_consistency=True, bump=True, calibration=cal)
    return out


def gauntlet_stats(rec, prefix, rules):
    """The gauntlet2 consistency statistics of one fit under the frozen Kepler noise model and thresholds."""
    screen3._apply_gauntlet(rules)
    if num(rec.get(f"{prefix}_n_epochs")) is None:
        return None
    ns = g2.noise_stats(rec, prefix)
    dof, ng = ns.get("dof_epoch"), ns.get("n_groups")
    p_epoch = float(chi2.sf(ns["q_epoch"], dof - 1)) if dof and dof >= 2 else None
    p_group = float(chi2.sf(ns["q_group"] / g2.GROUP_SCALE, ng - 1)) if ng and ng >= 2 else None
    exp_rest = num(rec.get(f"{prefix}_exp_rest"))
    return dict(
        obs=num(rec.get(f"{prefix}_obs")), exp=num(rec.get(f"{prefix}_exp")),
        top_epoch=rec.get(f"{prefix}_top_epoch"), obs_top=num(rec.get(f"{prefix}_obs_top")),
        obs_rest=num(rec.get(f"{prefix}_obs_rest")), exp_rest=exp_rest,
        testable=bool(exp_rest is not None and exp_rest >= g2.E_MIN), E_MIN=g2.E_MIN,
        z_rest=ns["z_rest"], Z_REST_MIN=g2.Z_REST_MIN, z_pass=bool(ns["z_rest"] >= g2.Z_REST_MIN),
        p_group=p_group, P_GROUP_MIN=g2.P_GROUP_MIN,
        group_pass=None if p_group is None else bool(p_group >= g2.P_GROUP_MIN),
        p_epoch=p_epoch, P_EPOCH_MIN=g2.P_EPOCH_MIN,
        epoch_pass=None if p_epoch is None else bool(p_epoch >= g2.P_EPOCH_MIN),
        verdict_all_switches=_verdict_all(rec, prefix, rules),
        epochs=rec.get(f"{prefix}_epochs"), groups=rec.get(f"{prefix}_groups"))


def _verdict_all(rec, prefix, rules):
    saved = dict(g2.ON)
    g2.ON.update(z=True, group=True, epoch=True)
    try:
        return g2.consistency_verdict(rec, prefix)
    finally:
        g2.ON.clear()
        g2.ON.update(saved)


def load_fixed(case):
    """load_record with the 'aligned' rerun merged last. The frozen screen3.merge drops every key ending in _<part>
    (it means dlnz_drop1, runs_drop1, ...), so merging part_drop1.json after part_aligned.json (sorted order) also
    drops dlnz_aligned_drop1 / runs_aligned_drop1 and the aligned test reads 'unresolved'. Rules that do not use
    'aligned' (v2dec) are unaffected."""
    d = case_dir(case["case_id"])
    if not (d / "detect.json").exists():
        return None
    st = json.loads((d / "detect.json").read_text())
    rec = dict(st["rec"])
    parts = sorted(f.stem[5:] for f in d.glob("part_*.json"))
    for p in [p for p in parts if p != "aligned"] + [p for p in parts if p == "aligned"]:
        rec = screen3.merge(rec, json.loads((d / f"part_{p}.json").read_text())["result"], p)
    rec["_det_best"] = st.get("det_best")
    rec["_no_signal"] = st.get("done") == "no_signal"
    return rec


def part_rows(new, old, rules):
    rows = []
    for part in screen3.ALL_PARTS:
        f = case_dir(NEW["case_id"]) / f"part_{part}.json"
        minutes = json.loads(f.read_text()).get("minutes") if f.exists() else None
        row = dict(part=part, dlnz=num(new.get(f"dlnz_{part}")), runs=new.get(f"runs_{part}"),
                   cand=new.get(f"cand_{part}"), error=new.get(f"error_{part}"), note=new.get(f"note_{part}"),
                   minutes=minutes, dlnz_frozen_screen=num(old.get(f"dlnz_{part}")) if old else None)
        if part == "aligned":
            row.update(dlnz_aligned_drop1=num(new.get("dlnz_aligned_drop1")),
                       runs_aligned_drop1=new.get("runs_aligned_drop1"),
                       aligned_drop1_note=new.get("aligned_drop1_note"),
                       frozen_screen_aligned_drop1=num(old.get("dlnz_aligned_drop1")) if old else None)
        if part == "aligned_s":
            row.update({k: new.get(k) for k in ("align_model", "align_n", "align_tau_min", "align_shrink_med",
                                                 "align_smooth_rms_min")})
        if part == "cap":
            row["cap_ln_prior_mass"] = num(new.get("cap_ln_prior_mass"))
        for name, r in rules.items():
            row[f"outcome_{name}"] = " | ".join(screen3.part_outcome(new, part, r)) if r.role(part) != "off" else "off"
        rows.append(row)
    return rows


def main():
    rules = rule_sets()
    new = load_fixed(NEW)
    if new is None:
        raise SystemExit("no record for full|KOI-2092.03 yet")
    old = load_fixed(OLD)
    missing = [p for p in screen3.ALL_PARTS if not (case_dir(NEW["case_id"]) / f"part_{p}.json").exists()]
    verdicts = {}
    for name, r in rules.items():
        v = screen3.verdict(screen3.with_channels(new, r), r)
        verdicts[name] = dict(status=v["status"], rejected=v["rejected"], unresolved=v["unresolved"],
                              untestable=v["untestable"], cautions=v["cautions"], outcomes=v["outcomes"],
                              channels=v["channels"])
    old_v = {}
    if old is not None:
        for name, r in rules.items():
            v = screen3.verdict(screen3.with_channels(old, r), r)
            old_v[name] = dict(status=v["status"], rejected=v["rejected"], unresolved=v["unresolved"])
    frozen = rules["v2dec"]
    screen3._apply_gauntlet(frozen)
    report = dict(
        pid=PID, pl_name=new.get("pl_name"), missing_parts=missing,
        first_look=dict(dlnz=num(new.get("dlnz")), dlnz_err=num(new.get("dlnz_err")),
                        jk_passed=new.get("jk_passed"), jk_dchi2=num(new.get("jk_dchi2")),
                        jk_dchi2_wo_top=num(new.get("jk_dchi2_wo_top")), jk_top_share=num(new.get("jk_top_share")),
                        det_warnings=new.get("det_warnings_vet") or new.get("det_warnings"),
                        reproduces_frozen_screen=bool(old is not None and num(old.get("dlnz")) == num(new.get("dlnz")))),
        quick_flags=screen3.quick_flags(new),
        gauntlet=dict(
            first_look=gauntlet_stats(new, "cons", frozen),
            bump=dict(ratio=num(new.get("bump_ratio")), BUMP_MAX=g2.BUMP_MAX,
                      passes=bool(num(new.get("bump_ratio")) is not None and new["bump_ratio"] < g2.BUMP_MAX),
                      dchi2=num(new.get("bump_dchi2")), moon_dchi2=num(new.get("moon_dchi2")),
                      dt_t14=num(new.get("bump_dt_t14"))),
            aligned_s=gauntlet_stats(new, "als_cons", frozen),
            cap=gauntlet_stats(new, "cap_cons", frozen)),
        parts=part_rows(new, old, rules),
        verdicts=verdicts, frozen_screen_verdicts=old_v,
        rules={k: r.to_dict() for k, r in rules.items()})
    (HERE / "report.json").write_text(json.dumps(report, indent=1, default=str))

    fl = report["first_look"]
    print(f"{PID} first look ln B {fl['dlnz']:.2f} +- {fl['dlnz_err']:.2f}  (same as frozen screen: "
          f"{fl['reproduces_frozen_screen']})   missing parts: {missing or 'none'}")
    print("quick flags:", report["quick_flags"] or "none")
    print(f"\n{'part':10s} {'lnB':>7s} {'frozen':>7s}  {'min':>5s}  runs")
    for r in report["parts"]:
        d = "-" if r["dlnz"] is None else f"{r['dlnz']:.2f}"
        o = "-" if r["dlnz_frozen_screen"] is None else f"{r['dlnz_frozen_screen']:.2f}"
        m = "-" if r["minutes"] is None else f"{r['minutes']:.1f}"
        extra = ""
        if r["part"] == "aligned":
            extra = f"  drop1 {r['dlnz_aligned_drop1']} ({r['runs_aligned_drop1']})"
        if r["part"] == "aligned_s":
            extra = f"  align {r['align_model']} n={r['align_n']}"
        print(f"{r['part']:10s} {d:>7s} {o:>7s}  {m:>5s}  {r['runs'] or ''}{extra}"
              f"{'  ERROR ' + str(r['error']) if r['error'] else ''}")
    for k in ("first_look", "aligned_s", "cap"):
        s = report["gauntlet"][k]
        if s is None:
            print(f"\ngauntlet {k}: no consistency measurement")
            continue
        print(f"\ngauntlet {k}: obs {s['obs']:.1f} exp {s['exp']:.1f}; outside top epoch {s['obs_rest']:.1f} vs "
              f"exp {s['exp_rest']:.1f} (testable: {s['testable']})")
        print(f"  z_rest {s['z_rest']:.2f} (min {s['Z_REST_MIN']:.2f}) pass={s['z_pass']}; "
              f"p_group {s['p_group']} (min {s['P_GROUP_MIN']:.3g}) pass={s['group_pass']}; "
              f"p_epoch {s['p_epoch']} (min {s['P_EPOCH_MIN']:.3g}) pass={s['epoch_pass']}; "
              f"verdict with all switches: {s['verdict_all_switches']}")
    b = report["gauntlet"]["bump"]
    print(f"\nstatic bump ratio {b['ratio']:.3f} (max {b['BUMP_MAX']:.3f}) pass={b['passes']}")
    print("\nverdicts (full screening | frozen screen record):")
    for name, v in verdicts.items():
        ov = old_v.get(name, {})
        print(f"  {name:7s} {v['status']:10s} | {ov.get('status', '-')}")
        for why in v["rejected"]:
            print(f"           reject: {why}")
        for why in v["unresolved"]:
            print(f"           unresolved: {why}")
        for why in v["untestable"]:
            print(f"           untestable: {why}")


if __name__ == "__main__":
    main()
