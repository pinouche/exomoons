"""Replay v1 and v2 on confirmed hosts using stored detection and screening measurements.

Injection passes count only the available checks that differ between the rules.
The scorecard reports stage-B coverage separately from those verdicts.
Usage: gauntlet_v2_score.py [CONTROLS.csv ...]   -> prints and writes RESULTS/v2/scorecard.json
"""
import json
import os
import sys
from collections import Counter
from tempfile import NamedTemporaryFile

import pandas as pd


def family(f):
    if f.startswith("no signal"):
        return "not a signal"
    if f.startswith("Pandora evidence inconsistent across transits"):
        return "consistency gate (v2, Pandora channel only)"
    if f.startswith(("known TTV", "known companion")):
        return "known TTV / companion"
    if f.startswith("no moon transit once each"):
        return "aligned (current)"
    if "moon transit rests on one" in f or "moon transit not testable without" in f:
        return "aligned drop-1 (current)"
    if "vanishes without" in f or "too few transits to test without" in f:
        return "drop1 / drop2 (current)"
    if f.startswith("no moon transit once timing"):
        return "aligned_s (v2)"
    if "aligned moon" in f:
        return "aligned_s consistency (v2)"
    if "moon not visible in enough transits" in f:
        return "consistency untestable (v2)"
    if f.startswith("a dip at the same place"):
        return "static bump (v2)"
    if f.startswith("no moon of physical density"):
        return "density cap (v2)"
    if "prior edge" in f or "wider planet priors" in f:
        return "prior edge"
    if "not robust" in f:
        return "detrending / seed"
    if "GP" in f:
        return "simultaneous GP"
    if "free transit depth" in f:
        return "free depth"
    if f.startswith(("TTVs", "TDVs", "stacked", "stacking")):
        return "TTV / TDV / stacking channel"
    if "shift in wing" in f or "background" in f:
        return "centroid / background"
    if "transit" in f and ("missing" in f or "shallower" in f or "deeper" in f or "steps" in f):
        return "per-transit depth"
    return f


SHARED_RERUNS = ["wide", "depth", "gp", "w3", "w6", "cosine", "sap", "seed3", "seed2", "wing"]
INJECTION_KEY = ["pid", "r_moon_re", "a_frac", "seed"]
RULES = ("old", "v2")
STAGE_B_STATES = ("screened", "pending", "errored", "no_signal")
VERDICTS = ("pass", "rejected", "untestable", "errored", "no_signal")
INJECTION_SCOPE = ("Development injections used in calibration or switch selection. "
                   "Verdicts reflect the available checks that differ between v1 and v2.")


def reference_channels(row):
    from exomoons import vet

    other = any(vet._yes(row.get(k)) for k in ("sig_ttv", "sig_tdv", "sig_ose"))
    old = vet._yes(row.get("sig_pandora_old", row.get("sig_pandora", row.get("signal_old"))))
    return old, other


def detection_signals(row):
    """Replay v2's Pandora gate using measurements from this detection fit."""
    from exomoons import gauntlet2 as g2

    # Legacy detection CSVs omitted the search status. The producer emits stage
    # "detection" only after a successful planet fit.
    old, other = reference_channels(row)
    return old or other, g2.sig_pandora_v2({"status": "ok", **row}) or other


def verdicts(rec, diff=False):
    """(old flags, v2 flags) of one stored record. diff: the reruns both rule sets share count as not run (the
    injections' differential screening, EXOMOONS_V2_DIFF=1)"""
    from exomoons import gauntlet2 as g2
    from exomoons import vet
    m = json.loads(rec) if isinstance(rec, str) else rec
    m = dict(m)
    if diff:
        gone = set(str(m.get("pandora_cancelled") or "").split(",")) - {""}
        m["pandora_cancelled"] = ",".join(sorted(gone | set(SHARED_RERUNS)))
        for part in SHARED_RERUNS:
            m.pop(f"error_{part}", None)
    old_pandora, other = reference_channels(m)
    mo = dict(m, sig_pandora=old_pandora)
    old = (vet.screen_flags(mo, gauntlet="v1", differential=diff)[0]
           if old_pandora or other else ["no signal (old rules)"])
    new = g2.flags_v2(m, require_complete=not diff, differential=diff)[0]
    return old, new


def table(flag_lists):
    fams = [sorted({family(f) for f in fl}) for fl in flag_lists]
    c_any = Counter(x for f in fams for x in f)
    c_only = Counter(f[0] for f in fams if len(f) == 1)
    return pd.DataFrame([dict(test=k, any=n, alone=c_only.get(k, 0)) for k, n in c_any.most_common()],
                        columns=["test", "any", "alone"])


def verdict_status(flags):
    if not flags:
        return "pass"
    if flags[0].startswith("no signal"):
        return "no_signal"
    if any(f.startswith("vetting failed:") or (f.startswith("Pandora rerun ") and " failed:" in f) for f in flags):
        return "errored"
    return "untestable" if all(f.startswith("untestable: ") for f in flags) else "rejected"


def score_screen(row, diff=False):
    """Classify a stage-B attempt and replay its record, when present."""
    if row.get("stage") in ("error", "planet fit") or isinstance(row.get("error"), str):
        return "errored", None, None
    rec = row.get("record")
    if isinstance(rec, str):
        try:
            m = json.loads(rec)
            if isinstance(m, dict) and m:
                return "screened", *verdicts(m, diff)
        except ValueError:
            pass
        return "errored", None, None
    if row.get("stage") == "detection":
        # A legacy attempt may have returned early under an older gate. If it
        # now triggers, only a new screen can establish a verdict.
        has_signal = any(detection_signals(row))
        return ("pending" if has_signal else "no_signal"), None, None
    return "errored", None, None


def attach_verdicts(rows, results):
    rows[["screening_status", "flags_old", "flags_v2"]] = pd.DataFrame(
        results, index=rows.index, columns=["screening_status", "flags_old", "flags_v2"])
    for rule in RULES:
        rows[f"verdict_{rule}"] = rows[f"flags_{rule}"].map(
            lambda flags: verdict_status(flags) if isinstance(flags, list) else None)
        rows[f"pass_{rule}"] = rows[f"verdict_{rule}"].eq("pass")


def coverage(rows):
    counts = rows.screening_status.value_counts()
    return {f"stage_b_{state}": int(counts.get(state, 0)) for state in STAGE_B_STATES}


def verdict_counts(rows):
    counts = {}
    for rule in RULES:
        tally = rows[f"verdict_{rule}"].value_counts()
        counts.update({f"{verdict}_{rule}": int(tally.get(verdict, 0)) for verdict in VERDICTS})
    return counts


def rejection_table(rows, rule):
    return table(rows.loc[rows[f"verdict_{rule}"].eq("rejected"), f"flags_{rule}"])


def missing_v2_reruns(record):
    """Whether a partial pass still lacks an enabled v2 Pandora rerun."""
    from exomoons import gauntlet2 as g2

    m = json.loads(record)
    old_pandora, _ = reference_channels(m)
    return (old_pandora or g2.sig_pandora_v2(m)) and any(
        g2.part_enabled(part) and g2._num(m.get(f"dlnz_{part}"), None) is None
        for part in ("aligned_s", "cap")
    )


def score_injections(R):
    from exomoons import gauntlet2 as g2

    det = pd.read_csv(R / "v2" / "e2e_v2_detect.csv")
    det = det[det.pid.isin(g2.confirmed_pids())].copy()
    path = R / "v2" / "e2e_v2.csv"
    if path.exists():
        scr = pd.read_csv(path)
        # Keep the stage-B fit distinct from stage A. The rerun can produce
        # different detection measurements even under identical thresholds.
        scr = scr.assign(stage_b_row=scr.to_dict("records"))
        det = det.merge(scr[INJECTION_KEY + ["stage_b_row"]], on=INJECTION_KEY, how="left", validate="one_to_one")
    else:
        det["stage_b_row"] = None

    counts, results = [], []
    for row in det.to_dict("records"):
        detected = row["stage"] == "detection"
        old, new = detection_signals(row) if detected else (False, False)
        # Match the producer's stage-B queue, which also includes evidence
        # above threshold that was turned away by both gates.
        eligible = detected and (old or g2._num(row.get("dlnz")) >= 3)
        attempt = row["stage_b_row"]
        missing = eligible and not isinstance(attempt, dict)
        counts.append((not detected, old, new, eligible, missing))
        if eligible and not missing:
            results.append(score_screen(attempt, diff=True))
        else:
            results.append(("pending" if eligible else "not_eligible", None, None))
    cols = ["detection_errored", "signal_old", "signal_v2", "stage_b_eligible", "stage_b_missing"]
    det[cols] = pd.DataFrame(counts, index=det.index, columns=cols)
    attach_verdicts(det, results)
    comp = pd.DataFrame([
        dict(radius=radius, injected=len(rows), **{k: int(rows[k].sum()) for k in cols},
             **coverage(rows), **verdict_counts(rows),
             incomplete_v2=sum(any(f.startswith("untestable: missing Pandora reruns") for f in flags)
                               for flags in rows.flags_v2 if isinstance(flags, list)))
        for radius, rows in [*det.groupby("r_moon_re"), ("all", det)]
    ])
    return det, comp, rejection_table(det, "old"), rejection_table(det, "v2")


def score_records(path):
    from exomoons import gauntlet2 as g2
    r = pd.read_csv(path)
    r = r[r.pid.isin(g2.confirmed_pids())].copy()
    attach_verdicts(r, [score_screen(row) for row in r.to_dict("records")])
    return r, rejection_table(r, "old"), rejection_table(r, "v2")


def provenance():
    from exomoons import gauntlet2 as g2
    from exomoons.config import MISSION, RESULTS, RUN

    cal_keys = ("Z_REST_MIN", "P_GROUP_MIN", "P_EPOCH_MIN", "GROUP_SCALE", "BUMP_MAX",
                "S2_EPOCH", "K_EPOCH", "S2_GROUP", "K_GROUP", "EXP_MIN_TERM", "E_MIN")
    use_decisions = os.getenv("EXOMOONS_V2_DECISIONS", "1") != "0" and g2.V2_DECISIONS.exists()
    return dict(
        run=RUN,
        mission=MISSION,
        rule_version=g2.rule_version(),
        calibration=dict(file=str(g2.V2_CALIBRATION.relative_to(RESULTS)) if g2.V2_CALIBRATION.exists() else None,
                         values={k: getattr(g2, k) for k in cal_keys}),
        decisions=dict(file=str(g2.V2_DECISIONS.relative_to(RESULTS)) if use_decisions else None, on=dict(g2.ON)),
        density_cap_kg_m3=g2.RHO_CAP,
        reference_detection="Stored v1 Pandora, TTV, TDV and OSE channel decisions from the reference search.",
        injection_comparison=INJECTION_SCOPE,
        injection_signals="Signal counts replay stage-A detections. Rule verdicts replay stage-B records.",
        injection_pending="stage_b_missing counts pending injections without a stage-B row.",
        injection_partial_passes="incomplete_v2 counts would-be passes missing an enabled rerun, excluded from passes.",
    )


def main(controls):
    from exomoons.config import RESULTS as R
    pd.set_option("display.width", 220)
    pd.set_option("display.max_colwidth", 120)
    out = {"provenance": provenance()}
    if (R / "v2" / "e2e_v2_detect.csv").exists():
        _, comp, t_old, t_new = score_injections(R)
        print("== Clean-host injected moons on confirmed hosts\n" + INJECTION_SCOPE)
        print(comp.to_string(index=False))
        print("\n-- current rules, screened moons: tests that reject them (any / alone)\n" + t_old.to_string(index=False))
        print("\n-- v2, screened moons\n" + t_new.to_string(index=False))
        out["injections"] = comp.to_dict("records")
    if (R / "v2" / "real_records.csv").exists():
        r, _, t_new = score_records(R / "v2" / "real_records.csv")
        print(f"\n== Real signals: {len(r)} attempts; v1 passes {r.pass_old.sum()}, v2 passes {r.pass_v2.sum()}")
        cols = ["pid", "flags_old", "flags_v2"]
        print("\nsurvivors under either rule set:\n" + r.loc[r.pass_old | r.pass_v2, cols].to_string(index=False))
        print("\n-- v2 on real signals: tests that reject them (any / alone)\n" + t_new.to_string(index=False))
        out["real"] = dict(n=len(r), **coverage(r), **verdict_counts(r),
                           survivors_old=r.loc[r.pass_old, "pid"].tolist(), survivors_v2=r.loc[r.pass_v2, "pid"].tolist())
    for c in controls:
        r, _, _ = score_records(R / "v2" / c)
        print(f"\n== Controls {c}: {len(r)} confirmed-host placements")
        print(r.groupby("pid")[["pass_old", "pass_v2"]].sum().to_string())
        out[c] = dict(n=len(r), **coverage(r), **verdict_counts(r),
                      signals_old=sum(any(reference_channels(row)) for row in r.to_dict("records")))
    path = R / "v2" / "scorecard.json"
    with NamedTemporaryFile(mode="w", dir=path.parent, encoding="utf-8", delete=False) as tmp:
        try:
            tmp.write(json.dumps(out, indent=1, allow_nan=False) + "\n")
            tmp.close()
            os.replace(tmp.name, path)
        finally:
            if os.path.exists(tmp.name):
                os.unlink(tmp.name)


if __name__ == "__main__":
    main(sys.argv[1:])
