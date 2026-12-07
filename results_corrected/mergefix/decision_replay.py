"""Replay the rule decision (c3_rule_decision.py decide) with the fixed screen3.merge, writing nothing outside
results_corrected/mergefix/decision/ (the frozen decision.json, calibration_cal.json and rules_frozen.json stay as they
are), then compare with the frozen decision.

Run from the repository root (same mission as the original decide step):
    results_corrected/run.sh tess results_corrected/mergefix/decision_replay.py
"""
import json
import sys
from pathlib import Path

HERE = Path(__file__).resolve().parent
C3 = HERE.parent
sys.path.insert(0, str(C3 / "code" / "scripts"))
import c3_rule_decision as rd  # noqa: E402

NEW = HERE / "decision"
_json, _csv = rd.write_json, rd.write_csv


def _safe(path):
    path = Path(path)
    return path if NEW in path.parents else NEW / path.name


rd.OUT = NEW
rd.write_json = lambda path, obj: _json(_safe(path), obj)
rd.write_csv = lambda path, df: _csv(_safe(path), df)


def main():
    rd.main("decide")
    old = json.loads((C3 / "rule_decision" / "decision.json").read_text())
    new = json.loads((NEW / "decision.json").read_text())
    cal_same = (json.loads((C3 / "rule_decision" / "calibration_cal.json").read_text())
                == json.loads((NEW / "calibration_cal.json").read_text()))
    rules_same = (json.loads((C3 / "rules_frozen.json").read_text())["rules"]
                  == json.loads((NEW / "rules_frozen.json").read_text())["rules"]) \
        if (NEW / "rules_frozen.json").exists() else None
    diffs = []
    for a, b in zip(old["table"], new["table"]):
        for k in a:
            if a[k] != b.get(k):
                diffs.append(dict(config=a["config"], field=k, frozen=a[k], fixed=b.get(k)))
    out = dict(calibration_identical=cal_same, frozen_rules_identical=rules_same,
               chosen_frozen=old["chosen"], chosen_fixed=new["chosen"],
               choice_at_bounds_frozen=old["choice_at_bounds"], choice_at_bounds_fixed=new["choice_at_bounds"],
               determinate_fixed=new["determinate"], table_changes=diffs)
    (HERE / "decision_comparison.json").write_text(json.dumps(out, indent=1, default=str))
    print(json.dumps({k: v for k, v in out.items() if k != "table_changes"}, indent=1))
    for d in diffs:
        print(f"  {d['config']:7s} {d['field']:32s} {d['frozen']} -> {d['fixed']}")


if __name__ == "__main__":
    main()
