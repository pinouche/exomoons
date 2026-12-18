import json
import os
import sys
from concurrent.futures import Future
from contextlib import nullcontext
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, mock

import pandas as pd

from exomoons import config, gauntlet2, inject, search

with mock.patch.object(sys, "path", [str(Path(__file__).resolve().parents[1] / "scripts"), *sys.path]), \
        mock.patch.dict(os.environ):
    import gauntlet_v2_e2e as v2
    import kepler_end_to_end as e2e


class InjectionResumeTests(TestCase):
    def setUp(self):
        self.results = Path(self.enterContext(TemporaryDirectory()))
        self.enterContext(mock.patch.object(config, "RESULTS", self.results))
        self.enterContext(mock.patch.object(config, "GAUNTLET", "v1"))
        self.enterContext(mock.patch.object(search, "OUT", self.results))
        self.enterContext(mock.patch.object(inject, "RADII", (1.0, 2.0)))
        self.enterContext(mock.patch.object(inject, "FRACS", (0.25,)))
        self.enterContext(mock.patch.object(inject, "hill_radius", return_value=1e10))
        self.enterContext(mock.patch.dict(os.environ, E2E_TAG="", E2E_PLAN="", EXOMOONS_V2_ORDER=""))
        for name in ("e2e_targets.csv", "search_results_ranked.csv"):
            pd.DataFrame([{"pid": "host"}]).to_csv(self.results / name, index=False)
        host = self.results / search.safe_name("host")
        host.mkdir()
        (host / "summary.json").write_text(json.dumps({"row": {"g_k": 0.1, "g_P": 30, "rs": 1, "ms": 1,
                                                             "mp_used_me": 100}}))
        self.trials = [dict(pid="host", r_moon_re=radius, a_frac=0.25, seed=7000 + i)
                       for i, radius in enumerate(inject.RADII)]

    def run_with_worker(self, runner, worker, *args, **kwargs):
        submitted = []

        def submit(fn, job_args, protocol=None):
            self.assertIsNone(protocol)
            submitted.append(job_args)
            future = Future()
            future.set_result({**dict(zip(e2e.INJECTION_KEY, job_args[:4])), **worker(job_args)})
            return future

        pool = mock.Mock(submit=submit)
        with mock.patch.object(runner, "ProcessPoolExecutor", return_value=nullcontext(pool)):
            runner.run(1, *args, **kwargs)
        return [args[3] for args in submitted]

    def test_detect_only_signal_is_screened_on_resume(self):
        path = self.results / "e2e_injections.csv"

        def detect(args):
            self.assertTrue(args[5])
            return dict(stage="detection", rule_version="v1",
                        why="signal (detect-only run)" if args[3] == 7000 else "no signal")

        def screen(args):
            self.assertFalse(args[5])
            return dict(stage="screening", parts_mode="full", rule_version="v1")

        self.assertCountEqual(self.run_with_worker(e2e, detect, detect_only=True), [7000, 7001])
        self.assertEqual(self.run_with_worker(e2e, detect, detect_only=True), [])
        initial = pd.read_csv(path)
        for redo in (False, True):
            with self.subTest(redo_screening=redo):
                initial.to_csv(path, index=False)
                self.assertEqual(self.run_with_worker(e2e, screen, redo_screening=redo), [7000])
                saved = pd.read_csv(path).set_index("seed")
                self.assertTrue(saved.index.is_unique)
                self.assertEqual(saved.loc[7000, "stage"], "screening")
                self.assertEqual(saved.loc[7001, "why"], "no signal")
                self.assertEqual(self.run_with_worker(e2e, screen), [])
        self.assertEqual(self.run_with_worker(e2e, screen, redo_screening=True), [7000])

    def test_legacy_and_different_rule_versions_are_retried(self):
        path = self.results / "e2e_injections.csv"
        pd.DataFrame([{**self.trials[0], "stage": "detection", "why": "signal (detect-only run)"},
                      {**self.trials[1], "stage": "planet fit"}]).to_csv(path, index=False)

        def worker(args):
            return dict(stage="screening", parts_mode="full", rule_version=e2e.screening_rule_version())

        self.assertCountEqual(self.run_with_worker(e2e, worker), [7000, 7001])
        self.assertEqual(pd.read_csv(path).set_index("seed").loc[7000, "rule_version"], "v1")
        with mock.patch.object(config, "GAUNTLET", "v2"):
            self.assertCountEqual(self.run_with_worker(e2e, worker), [7000, 7001])
            self.assertEqual(pd.read_csv(path).set_index("seed").loc[7000, "rule_version"], gauntlet2.rule_version())
            self.assertEqual(self.run_with_worker(e2e, worker), [])

    def test_v2_switches_screening_modes_without_reusing_old_screening(self):
        folder = self.results / "v2"
        folder.mkdir()
        pd.DataFrame(self.trials).to_csv(folder / "e2e_plan.csv", index=False)
        pd.DataFrame([dict(trial, dlnz=4, signal_old=True, sig_ttv=False, sig_tdv=False, sig_ose=False)
                      for trial in self.trials]).to_csv(folder / "e2e_v2_detect.csv", index=False)
        path = folder / "e2e_v2.csv"
        version = f"v1+{gauntlet2.rule_version()}"
        pd.DataFrame([dict(self.trials[0], stage="screening", parts_mode="diff", rule_version=version),
                      dict(self.trials[1], stage="detection", why="no signal", rule_version=version)]).to_csv(
                          path, index=False)

        def worker(args):
            self.assertTrue(args[5])
            return dict(stage="screening", parts_mode="diff" if v2.DIFF_ONLY else "full",
                        rule_version=f"v1+{gauntlet2.rule_version()}")

        with mock.patch.object(gauntlet2, "confirmed_pids", return_value={"host"}):
            with mock.patch.object(v2, "DIFF_ONLY", True):
                self.assertCountEqual(self.run_with_worker(v2, worker, "screen"), [7000, 7001])
            with mock.patch.object(v2, "DIFF_ONLY", False):
                self.assertCountEqual(self.run_with_worker(v2, worker, "screen"), [7000, 7001])
                saved = pd.read_csv(path).set_index("seed")
                self.assertTrue(saved.index.is_unique)
                self.assertEqual(saved.loc[7000, "parts_mode"], "full")
                self.assertEqual(self.run_with_worker(v2, worker, "screen"), [])
                with mock.patch.dict(gauntlet2.ON, cap=not gauntlet2.ON["cap"]):
                    self.assertCountEqual(self.run_with_worker(v2, worker, "screen"), [7000, 7001])

    def test_plan_shrink_and_same_id_new_geometry(self):
        def worker(_):
            return dict(stage="detection",why="no signal",rule_version="v1")
        self.run_with_worker(e2e,worker)
        plan = self.results/"plan.csv"
        pd.DataFrame(self.trials[:1]).to_csv(plan,index=False)
        with mock.patch.dict(os.environ,E2E_PLAN=str(plan)):
            self.assertEqual(self.run_with_worker(e2e,worker),[])
            self.assertEqual(pd.read_csv(self.results/"e2e_injections.csv").seed.tolist(),[7000])
            p = self.results/"host/summary.json"
            data = json.loads(p.read_text())
            data["row"]["g_k"] = .11
            p.write_text(json.dumps(data))
            self.assertEqual(self.run_with_worker(e2e,worker),[7000])
