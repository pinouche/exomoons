import json
import sys
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, mock

import pandas as pd

from exomoons import gauntlet2

with mock.patch.object(sys, "path", [str(Path(__file__).resolve().parents[1] / "scripts"), *sys.path]):
    import gauntlet_v2_validate as validate


class ValidationTests(TestCase):
    def setUp(self):
        self.calibration = {k: getattr(gauntlet2, k) for k in validate.CALIBRATION_KEYS}
        self.enterContext(mock.patch.multiple(gauntlet2, **self.calibration))
        self.on = dict.fromkeys(gauntlet2.ON, False) | {"epoch": True, "aligned_s": True}
        self.enterContext(mock.patch.dict(gauntlet2.ON))
        self.protocol = dict(run=validate.RUN, on=self.on, calibration=self.calibration,
                             development_hosts=[10], plan=[dict(pid="b", tic=20, seed=1, r_moon_re=3, a_frac=.25)])
        self.ranked = pd.DataFrame(dict(pid=["a", "a.02", "b"], tic=[10, 10, 20]))

    def test_sibling_planets_share_a_fold_and_cannot_enter_holdout(self):
        hosts = validate.host_ids(self.ranked, self.ranked)
        folds = validate.fold_ids(hosts)
        self.assertEqual(folds[0], folds[1])
        self.assertNotEqual(folds[0], folds[2])
        with TemporaryDirectory() as output:
            out = Path(output)
            path = out / "protocol.json"
            path.write_text(json.dumps(self.protocol))
            validate.read_protocol(out, self.ranked)
            self.protocol["plan"][0].update(pid="a.02", tic=10)
            path.write_text(json.dumps(self.protocol))
            with self.assertRaisesRegex(ValueError, "overlaps development hosts"):
                validate.read_protocol(out, self.ranked)

    def test_holdout_uses_frozen_settings_and_reports_missing_screen(self):
        with TemporaryDirectory() as output:
            out = Path(output)
            cal = self.protocol["calibration"] = {**self.calibration, "P_EPOCH_MIN": .01}
            (out / "protocol.json").write_text(json.dumps(self.protocol))
            validate.apply_protocol(self.protocol)
            version = validate.protocol_version(self.protocol)
            trial = {k: v for k, v in self.protocol["plan"][0].items() if k != "tic"}
            row = dict(trial, stage="detection", dlnz=5, sig_pandora=True, det_candidate=True,
                       cons_n_epochs=2, cons_exp_rest=10, cons_epochs="1:100/10 2:10/10", bump_ratio=.1,
                       rule_version=version, code_version=validate.code_version())
            pd.DataFrame([row]).to_csv(out / "e2e_v2_detect.csv", index=False)
            gauntlet2.set_decisions(dict.fromkeys(self.on, False))
            result = validate.holdout(out, self.ranked)
            self.assertEqual(cal["P_EPOCH_MIN"], gauntlet2.P_EPOCH_MIN)
            self.assertEqual(result["code_version"], validate.code_version())
            self.assertEqual(result["gate"]["kept"], 0)
            self.assertEqual(result["gate"]["ci95_trials"][0], 0.0)
            self.assertEqual(result["differential_screen"]["coverage"], {"pending": 1})
            self.assertIsNone(result["differential_screen"]["retention"]["fraction"])

            screened = dict(trial, stage="screening", rule_version=version, code_version="code:b")
            pd.DataFrame([screened]).to_csv(out / "e2e_v2.csv", index=False)
            with self.assertRaisesRegex(ValueError, "different code"):
                validate.holdout(out, self.ranked)
            (out / "e2e_v2.csv").unlink()

            pd.DataFrame([dict(row, code_version=None)]).to_csv(out / "e2e_v2_detect.csv", index=False)
            with self.assertRaisesRegex(ValueError, "one recorded code version"):
                validate.holdout(out, self.ranked)

            row["rule_version"] = "stale"
            pd.DataFrame([row]).to_csv(out / "e2e_v2_detect.csv", index=False)
            with self.assertRaisesRegex(ValueError, "Finish the frozen holdout"):
                validate.holdout(out, self.ranked)

    def test_alignment_loss_requires_a_completed_rerun(self):
        trial = self.protocol["plan"][0]
        det = pd.DataFrame([dict(trial, dlnz=5)])
        rec = dict(status="ok", dlnz=5, sig_pandora=True, cons_exp_rest=20, cons_n_epochs=2, cons_epochs="1:10/10 2:20/20")
        missing = pd.DataFrame([dict(trial, stage="screening", record=json.dumps(rec))])
        self.assertEqual(validate.stage_b(det, missing, self.protocol).status.item(), "incomplete_reruns")
        rec["dlnz_aligned_s"] = 2
        screened = pd.DataFrame([dict(trial, stage="screening", record=json.dumps(rec))])
        result = validate.stage_b(det, screened, self.protocol).iloc[0]
        self.assertEqual(result.status, "screened")
        self.assertTrue(result.aligned_alone)
        self.assertFalse(result.kept)

    def test_code_version_tracks_source_and_interval_covers_fraction(self):
        code = validate.code_version()
        self.assertRegex(code, r"^code:[0-9a-f]{16}$")
        self.assertEqual(code, validate.code_version())
        low, high = validate.binomial_ci95(27, 27)
        self.assertAlmostEqual(low, 0.025 ** (1 / 27))
        self.assertEqual(high, 1.0)
        low, high = validate.binomial_ci95(7, 131)
        self.assertLess(low, 7 / 131)
        self.assertGreater(high, 7 / 131)

    def test_full_holdout_bounds_include_missing_followup(self):
        with TemporaryDirectory() as output:
            out = Path(output)
            self.protocol.update(parts_mode="full")
            (out / "protocol.json").write_text(json.dumps(self.protocol))
            validate.apply_protocol(self.protocol)
            trial = {k:v for k,v in self.protocol["plan"][0].items() if k != "tic"}
            row = dict(trial, stage="detection", dlnz=5, sig_pandora=True, det_candidate=True,
                       cons_n_epochs=2, cons_exp_rest=10, cons_epochs="1:10/10 2:10/10", bump_ratio=.1,
                       rule_version=validate.protocol_version(self.protocol), code_version=validate.code_version())
            pd.DataFrame([row]).to_csv(out/"e2e_v2_detect.csv",index=False)
            result = validate.holdout(out,self.ranked)
            self.assertEqual(result["full_screen"]["trigger_fraction_bounds"], [0.,1.])
            fitted = dict(row, status="ok", dlnz_aligned_s=4.)
            attempt = dict(row,stage="screening",parts_mode="full",record=json.dumps(fitted))
            pd.DataFrame([attempt]).to_csv(out/"e2e_v2.csv",index=False)
            result = validate.holdout(out,self.ranked)
            self.assertEqual(result["full_screen"]["unresolved"],1)
            self.assertEqual(result["differential_screen"]["retention"]["kept"],1)
            for part in ("w3","w6","cosine","sap","seed2","seed3","gp","depth"):
                fitted["cand_"+part] = True
                fitted["dlnz_"+part] = 5.
            pd.DataFrame([dict(attempt,record=json.dumps(fitted))]).to_csv(out/"e2e_v2.csv",index=False)
            result = validate.holdout(out,self.ranked)
            self.assertEqual(result["full_screen"]["trigger_fraction_bounds"], [1.,1.])

    def test_host_mean_and_interval_resist_replicating_one_host(self):
        def stats(n):
            return validate.retention(pd.Series([True]*n+[False]),pd.Series([10]*n+[20]))
        for key in ("hosts","mean_host_fraction","ci95_equal_host_hoeffding"):
            self.assertEqual(stats(1)[key], stats(100)[key])
