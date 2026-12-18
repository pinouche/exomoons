from concurrent.futures import Future
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, mock

import pandas as pd

from exomoons import gauntlet2, rank, vet


class V2ScreeningTests(TestCase):
    def setUp(self):
        decisions = gauntlet2.ON.copy()
        self.addCleanup(gauntlet2.set_decisions, decisions)
        gauntlet2.set_decisions(dict(cap=False, aligned_s=True, als_cons=False))
        self.enterContext(mock.patch.object(rank, "GAUNTLET", "v2"))
        self.enterContext(mock.patch.object(vet, "GAUNTLET", "v2"))
        self.enterContext(mock.patch.object(vet, "PANDORA_PARTS", ["aligned_s", "cap", "gp", "depth", "w3", "wing"]))
        self.signal = dict(pid="candidate", status="ok", sig_pandora=True, dlnz=5,
                           cons_n_epochs=2, cons_exp_rest=2 * gauntlet2.E_MIN, cons_epochs="1:18/18 2:18/18",
                           cons_groups="1:36/36", bump_ratio=0, n_sectors=1, det_cpu_s=0)
        self.aligned_inconsistent = dict(dlnz_aligned_s=3, als_cons_n_epochs=2,
                                         als_cons_exp_rest=2 * gauntlet2.E_MIN,
                                         als_cons_z_rest=gauntlet2.Z_REST_MIN - 1)

    def assert_decision(self, part, result, rejects):
        self.assertEqual(gauntlet2.part_rejects_v2(part, result), rejects)
        self.assertEqual(bool(gauntlet2.flags_v2({**self.signal, **result})[0]), rejects)

    def test_density_cap_obeys_decisions_in_all_three_paths(self):
        self.assertNotIn("cap", vet.pandora_parts())
        self.assert_decision("cap", {"dlnz_cap": 0}, False)
        self.assert_decision("cap", {"error_cap": "failed fit"}, False)

        gauntlet2.set_decisions({})
        self.assertIn("cap", vet.pandora_parts())
        self.assert_decision("cap", {"dlnz_cap": 0}, True)
        self.assert_decision("cap", {"dlnz_cap": 3}, False)

    def test_aligned_rerun_uses_each_switch_independently(self):
        low_evidence = dict(self.aligned_inconsistent, dlnz_aligned_s=0)
        for evidence_on, consistency_on in [(True, False), (False, True), (False, False), (True, True)]:
            with self.subTest(evidence_on=evidence_on, consistency_on=consistency_on):
                gauntlet2.set_decisions(dict(aligned_s=evidence_on, als_cons=consistency_on, z=True))
                self.assertEqual("aligned_s" in vet.pandora_parts(), evidence_on or consistency_on)
                self.assert_decision("aligned_s", low_evidence, evidence_on)
                self.assert_decision("aligned_s", self.aligned_inconsistent, consistency_on)
        gauntlet2.set_decisions(dict(aligned_s=False, als_cons=False))
        self.assert_decision("aligned_s", {"error_aligned_s": "failed fit"}, False)

    def test_disabled_rules_cannot_cancel_queued_checks(self):
        results = {"aligned_s": self.aligned_inconsistent, "cap": {"dlnz_cap": 0}, "gp": {"cand_gp": False},
                   "depth": {"cand_depth": True}, "w3": {"cand_w3": True}, "wing": {"cand_wing": True}}
        cand = pd.DataFrame([self.signal])
        pool = mock.Mock()
        jobs = {}

        def submit(fn, pid, part=None):
            future = Future()
            jobs[future] = part
            return future

        def complete(futures):
            for future in futures:
                if future.set_running_or_notify_cancel():
                    future.set_result(results.get(jobs[future], {}))
                yield future

        pool.submit.side_effect = submit
        for order in [["cap", "aligned_s", "depth", "w3", "gp"], ["gp", "cap", "aligned_s", "depth", "w3"]]:
            with self.subTest(order=order), mock.patch.object(rank, "ProcessPoolExecutor", return_value=nullcontext(pool)), \
                    mock.patch.object(rank, "as_completed", complete), \
                    mock.patch.object(rank, "add_physical_bounds", side_effect=lambda frame: frame):
                jobs.clear()
                v = rank.vet_all(cand, workers=1, rerun_all=True, parts=order).iloc[0].to_dict()
                self.assertNotIn("cap", jobs.values())
                self.assertEqual(set(jobs.values()) - {None}, {"aligned_s", "depth", "w3", "gp"})
                self.assertCountEqual([part for future, part in jobs.items() if future.cancelled()],
                                      ["aligned_s", "depth", "w3"] if order[0] == "gp" else [])
                self.assertEqual(gauntlet2.flags_v2({**self.signal, **v})[0],
                                 ["Pandora signal gone with a simultaneous GP noise model"])
                self.assertEqual(v.get("pandora_cancelled"), "aligned_s,depth,w3" if order[0] == "gp" else None)

    def test_saved_cancellations_leave_vetting_incomplete(self):
        cand = pd.DataFrame([self.signal])
        v = pd.DataFrame([dict(pid=self.signal["pid"], dlnz_cap=0, pandora_cancelled="gp,depth,w3,wing")])
        with TemporaryDirectory() as output, mock.patch.object(rank, "RESULTS", Path(output)), \
                mock.patch.object(rank, "add_physical_bounds", side_effect=lambda frame: frame):
            result = rank.combine(cand, v).iloc[0]
        self.assertFalse(result.survives)
        self.assertTrue(result.untestable)
        self.assertEqual(result["flags"], "untestable: missing Pandora reruns (aligned_s, depth, gp, w3)")
