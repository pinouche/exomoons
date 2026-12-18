"""Phase 4: every v2 test against the pre-agreed rule, from the stored records (no new fits).

These are the development records used for calibration and switch selection.
Use gauntlet_v2_validate.py holdout for prospective retention.

Rule (agreed before the survivors were looked at): a test stays only if it costs <= 5 % of clean injected moons AND
removes >= 50 % of the planet-only control false moons. For each test (v2's and the current rules' that v2 replaces)
it prints, on the run's confirmed planets only:
  moons   clean-host injected moons with ln B >= 3 (stage A for the consistency statistics and the static bump; the
          screened stage-B records, tests that differ, for the reruns): rejected by the test (any) and by it alone
  false   planet-only control false moons (constant and transit-matched controls, ln B >= 3 or another channel):
          rejected by the test (any) and alone
and, for whole configurations (current rules; v2 as built; v2 with one test off; v2 with the decisions file), the
injected moons kept, the control false moons kept and the real survivors.
Usage: gauntlet_v2_ablation.py   (EXOMOONS_RUN selects the mission)
"""
import json

import numpy as np
import pandas as pd
from scipy.stats import chi2


def gate_parts(r):
    """which consistency statistics reject a record (the gate's three tests)"""
    from exomoons import gauntlet2 as g2
    ns = g2.noise_stats(r)
    t = np.isfinite(ns["exp_rest"]) and ns["exp_rest"] >= g2.E_MIN
    return dict(
        z=bool(t and ns["z_rest"] < g2.Z_REST_MIN),
        group=bool(ns["n_groups"] >= 2 and ns["exp_rest_group"] >= g2.E_MIN
                   and chi2.sf(ns["q_group"], ns["n_groups"] - 1) < g2.P_GROUP_MIN),
        epoch=bool(t and ns["dof_epoch"] >= 2 and chi2.sf(ns["q_epoch"], ns["dof_epoch"] - 1) < g2.P_EPOCH_MIN))


def records(R):
    from exomoons import gauntlet2 as g2
    conf = g2.confirmed_pids()
    inj = pd.read_csv(R / "v2" / "e2e_v2.csv")
    inj = [json.loads(x) for x in inj[inj.pid.isin(conf) & inj.record.notna()].record]
    det = pd.read_csv(R / "v2" / "e2e_v2_detect.csv")
    det = det[det.pid.isin(conf) & (det.dlnz >= 3) & (det.stage != "error")].to_dict("records")
    ctl = []
    # Fixed retrospective development panel. Don't silently include future files.
    from exomoons.config import MISSION
    panels = ["constant_final", "constant_survivors", "constant_v2survivors", "transit_final"]
    if MISSION == "tess":
        panels += ["transit_ttv", "transit_v2survivors"]
    seen = set()
    for panel in panels:
        path = R / "v2" / f"controls_{panel}.csv"
        c = pd.read_csv(path)
        c = c[c.pid.isin(conf)]
        keys = list(zip(c.pid,c["mode"],c.shift_d.round(10)))
        if len(set(keys)) != len(keys) or seen.intersection(keys):
            raise ValueError(f"Duplicate control placement in {path}")
        seen.update(keys)
        records_ = c.get("record", pd.Series(index=c.index,dtype=object)).dropna()
        print(panel, "placements", len(c), "screen records", len(records_),
              "strong without record", int((c.dlnz.ge(3) & ~c.index.isin(records_.index)).sum()))
        ctl += [dict(json.loads(x), _file=path.name) for x in records_]
    real = pd.read_csv(R / "v2" / "real_records.csv")
    real = [json.loads(x) for x in real[real.pid.isin(conf) & real.record.notna()].record]
    return inj, det, ctl, real


def verdict_sets(recs, diff):
    """(old flags, v2 flags) per record with the current switches"""
    import gauntlet_v2_score as S
    return [S.verdicts(m, diff=diff) for m in recs]


def configs():
    from exomoons import gauntlet2 as g2
    base = dict.fromkeys(g2.ON, True)
    out = [("v2 as built", base)]
    for k in base:
        out.append((f"v2 without {k}", dict(base, **{k: False})))
    if g2.V2_DECISIONS.exists():
        out.append(("v2 with decisions_v2.json", json.loads(g2.V2_DECISIONS.read_text())["on"]))
    # hybrid: the consistency gate (per-epoch statistic) replaces only the first-look jackknife; the current aligned
    # and drop-1/drop-2 tests stay, no v2 rerun test (records whose old reruns never ran count as passing them)
    gate = dict.fromkeys(base, False) | dict(epoch=True)
    out.append(("hybrid: gate + current aligned/drop", dict(gate, _keep_old=True)))
    out.append(("hybrid + aligned_s", dict(gate, aligned_s=True, _keep_old=True)))
    return out


def set_config(on):
    """switches, and whether the current aligned / drop tests stay (hybrid)"""
    from exomoons import gauntlet2 as g2
    on = dict(on)
    keep = on.pop("_keep_old", False)
    g2.REPLACED, g2.REPLACED_PREFIX = ((), ("\0",)) if keep else (REPLACED0, PREFIX0)
    g2.set_decisions(on)


def main():
    from exomoons import gauntlet2 as g2
    from exomoons.config import RESULTS as R
    pd.set_option("display.width", 220)
    inj, det, ctl, real = records(R)
    print(f"{R.name}: {len(det)} injected moons with ln B >= 3 (stage A), {len(inj)} screened (stage B), "
          f"{len(ctl)} control false moons, {len(real)} real signals (confirmed planets)")
    # the gate's statistics and the static bump: stage A moons, and the controls with ln B >= 3
    g2.set_decisions({})
    ctl_p = [m for m in ctl if g2._num(m.get("dlnz")) >= 3 and isinstance(m.get("cons_epochs"), str)]
    rows = []
    for name, recs in [("moons", det), ("false", ctl_p)]:
        gp = pd.DataFrame([dict(gate_parts(r), bump=bool(g2._num(r.get("bump_ratio")) >= g2.BUMP_MAX)) for r in recs])
        for k in gp:
            others = gp.drop(columns=k).any(axis=1) if k != "bump" else gp[["z", "group", "epoch"]].any(axis=1)
            rows.append(dict(test=k, set=name, n=len(gp), any=int(gp[k].sum()), alone=int((gp[k] & ~others).sum())))
    t = pd.DataFrame(rows).pivot(index="test", columns="set", values=["n", "any", "alone"])
    print("\n-- consistency statistics and static bump (moons: stage A ln B >= 3; false: control false moons, ln B >= 3)")
    print(t.to_string())
    # whole configurations
    print("\n-- configurations: injected moons kept (of screened stage-B signals) / control false moons kept / real "
          "survivors")
    old_inj = verdict_sets(inj, True)
    old_ctl = verdict_sets(ctl, True)
    old_real = verdict_sets(real, False)
    res = [dict(config="current rules", moons_kept=sum(not o for o, _ in old_inj), false_kept=sum(not o for o, _ in old_ctl),
                real=", ".join(m["pid"] for m, (o, _) in zip(real, old_real) if not o))]
    global REPLACED0, PREFIX0
    REPLACED0, PREFIX0 = g2.REPLACED, g2.REPLACED_PREFIX
    for name, on in configs():
        set_config(on)
        vi = verdict_sets(inj, True)
        vc = verdict_sets(ctl, True)
        vr = verdict_sets(real, False)
        res.append(dict(config=name, moons_kept=sum(not v for _, v in vi), false_kept=sum(not v for _, v in vc),
                        real=", ".join(m["pid"] for m, (_, v) in zip(real, vr) if not v)))
    set_config(json.loads(g2.V2_DECISIONS.read_text())["on"] if g2.V2_DECISIONS.exists() else {})
    print(pd.DataFrame(res).to_string(index=False))
    print(f"\n(screened injected moons: {len(inj)}; control records with a signal: {len(ctl)})")


if __name__ == "__main__":
    main()
