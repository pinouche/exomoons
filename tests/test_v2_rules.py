import json
import os
import shutil
import subprocess
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase


ROOT = Path(__file__).resolve().parents[1]
CALIBRATION = "calibration_v2.json"
DECISIONS = "decisions_v2.json"
TESS_RULES = ROOT / "results_all2_rerun" / "v2"
CHECK_RULES = """
import json
from exomoons import search
g2 = search.gauntlet2
record = dict(cons_n_epochs=2, cons_exp_rest=20, cons_dof_epoch=2, cons_q_epoch=100)
print(json.dumps([g2.P_EPOCH_MIN, g2.ON, g2.consistency_verdict(record)]))
"""


class V2RulesTests(TestCase):
    def setUp(self):
        self.results = Path(self.enterContext(TemporaryDirectory()))
        self.rules = self.results / "v2"
        self.rules.mkdir()

    def start_v2(self, *, reference=False, **overrides):
        env = {key: value for key, value in os.environ.items() if not key.startswith("EXOMOONS_")}
        env.update(EXOMOONS_GAUNTLET="v2", EXOMOONS_RUN="all2_rerun")
        if not reference:
            env["EXOMOONS_RESULTS_DIR"] = str(self.results)
        env.update(overrides)
        return subprocess.run([sys.executable, "-c", CHECK_RULES], cwd=ROOT, env=env, capture_output=True, text=True)

    def test_reference_rules_apply_calibrated_epoch_rejection(self):
        for run in ("all2_rerun", "kepler2_rerun"):
            with self.subTest(run=run):
                result = self.start_v2(reference=True, EXOMOONS_RUN=run)
                self.assertEqual(result.returncode, 0, result.stderr)
                epoch_min, switches, verdict = json.loads(result.stdout)
                expected = json.loads((ROOT / f"results_{run}" / "v2" / CALIBRATION).read_text())
                self.assertEqual(epoch_min, expected["P_EPOCH_MIN"])
                self.assertGreater(epoch_min, 0)
                self.assertEqual({key for key, enabled in switches.items() if enabled}, {"epoch", "aligned_s"})
                self.assertEqual(verdict, "reject")

    def test_missing_files_require_explicit_defaults(self):
        result = self.start_v2()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(CALIBRATION, result.stderr)
        self.assertIn("EXOMOONS_V2_ALLOW_DEFAULTS=1", result.stderr)

        result = self.start_v2(EXOMOONS_V2_ALLOW_DEFAULTS="1")
        self.assertEqual(result.returncode, 0, result.stderr)
        epoch_min, switches, verdict = json.loads(result.stdout)
        self.assertEqual(epoch_min, 0)
        self.assertTrue(all(switches.values()))
        self.assertEqual(verdict, "untestable")

        shutil.copyfile(TESS_RULES / CALIBRATION, self.rules / CALIBRATION)
        result = self.start_v2()
        self.assertNotEqual(result.returncode, 0)
        self.assertIn(DECISIONS, result.stderr)

        result = self.start_v2(EXOMOONS_V2_DECISIONS="0")
        self.assertEqual(result.returncode, 0, result.stderr)
        epoch_min, switches, verdict = json.loads(result.stdout)
        self.assertGreater(epoch_min, 0)
        self.assertTrue(all(switches.values()))
        self.assertEqual(verdict, "reject")

    def test_incomplete_files_fail_even_with_defaults_enabled(self):
        (self.rules / CALIBRATION).write_text("{}")
        result = self.start_v2(EXOMOONS_V2_ALLOW_DEFAULTS="1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Invalid v2 calibration", result.stderr)

        shutil.copyfile(TESS_RULES / CALIBRATION, self.rules / CALIBRATION)
        (self.rules / DECISIONS).write_text('{"on": {"epoch": true}}')
        result = self.start_v2(EXOMOONS_V2_ALLOW_DEFAULTS="1")
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("Invalid v2 decisions", result.stderr)
