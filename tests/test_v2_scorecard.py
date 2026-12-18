import json
from pathlib import Path
from tempfile import TemporaryDirectory
from unittest import TestCase, mock

import pandas as pd

from exomoons import gauntlet2, rank, vet
from scripts import gauntlet_v2_score as score


class ScorecardTests(TestCase):
    def test_full_replay_matches_production_v2_verdicts(self):
        candidate = dict(status="ok", sig_pandora=True, sig_pandora_old=True, dlnz=5,
                         cons_n_epochs=3, cons_exp_rest=2 * gauntlet2.E_MIN)
        for part in ("gp", "depth", "w3", "w6", "sap", "cosine", "seed2", "seed3"):
            candidate.update({f"cand_{part}": True, f"dlnz_{part}": 5})
        cases = {
            "pass": ({"dlnz_cap": 3.0}, [], "pass"),
            "density": ({"dlnz_cap": 2.9}, ["no moon of physical density (<= 20 g/cm3)"], "rejected"),
            "failed": ({"error_cap": "fit failed"}, ["Pandora rerun cap failed: fit failed"], "errored"),
            "cancelled": ({"pandora_cancelled": "gp,depth,wing", "dlnz_cap": 3.},
                          ["untestable: missing Pandora reruns (depth, gp)"], "untestable"),
            "disabled": ({"dlnz_cap": 3., "error_aligned_s": "fit failed", "pandora_cancelled": "aligned_s,wing"}, [], "pass"),
            "old rerun failed": ({"dlnz_cap": 3., "error_drop1": "fit failed"}, [], "pass"),
        }
        candidates = pd.DataFrame([dict(candidate, pid=pid) for pid in cases])
        raw = pd.DataFrame([dict(pid=pid, **result) for pid, (result, _, _) in cases.items()])
        decisions = dict.fromkeys(gauntlet2.ON, False) | {"cap": True}
        with TemporaryDirectory() as output, mock.patch.dict(gauntlet2.ON, decisions):
            with mock.patch.object(rank, "GAUNTLET", "v2"), mock.patch.object(vet, "GAUNTLET", "v2"), \
                    mock.patch.object(vet, "PANDORA_PARTS", vet.V2_PANDORA_PARTS), \
                    mock.patch.object(rank, "RESULTS", Path(output)):
                ranked = rank.combine(candidates, raw).set_index("pid")
            with mock.patch.object(vet, "GAUNTLET", "v1"), \
                    mock.patch.object(vet, "PANDORA_PARTS", vet.V1_PANDORA_PARTS):
                for pid, (result, flags, verdict) in cases.items():
                    with self.subTest(case=pid):
                        record = json.dumps(dict(candidate, pid=pid) | result)
                        state, _, replayed = score.score_screen(dict(stage="screening", record=record))
                        self.assertEqual(state, "screened")
                        self.assertEqual(ranked.loc[pid, "flags"], " ; ".join(flags))
                        self.assertEqual(replayed, flags)
                        self.assertEqual(score.verdict_status(replayed), verdict)
                        self.assertEqual(ranked.loc[pid, "survives"], verdict == "pass")
                        self.assertEqual(ranked.loc[pid, "untestable"], verdict == "untestable")
                _, _, partial = score.score_screen(
                    dict(stage="screening", record=json.dumps(dict(candidate, dlnz_cap=3., pandora_cancelled="gp,depth"))),
                    diff=True,
                )
                self.assertEqual(partial, [])

    def test_stage_b_coverage_and_replayed_verdicts(self):
        first_look = dict(dlnz=5, sig_pandora=True, cons_n_epochs=3, cons_exp_rest=20)
        fitted = dict(status="ok", dlnz_aligned_s=5, dlnz_drop1=5, **first_look)
        base = dict(pid="confirmed", r_moon_re=3, a_frac=0.25)
        detect = [
            dict(base, seed=i, stage="detection", signal_v2=False, **first_look) for i in range(7)
        ] + [
            dict(base, seed=7, stage="error"),
            dict(base, seed=8, stage="detection", dlnz=0, signal_v2=True),
            dict(base, pid="unconfirmed", seed=9, stage="detection", **first_look),
        ]
        screen = [
            dict(base, seed=0, stage="screening", record=json.dumps(fitted)),
            dict(base, seed=1, stage="screening", record=json.dumps(dict(fitted, z_centr_col_wing=5, z_centr_col_follow=4))),
            dict(base, seed=2, stage="error"),
            dict(base, seed=4, stage="detection", dlnz=0, signal_v2=True),
            dict(base, seed=5, stage="detection", signal_v2=False, **first_look),
            dict(base, seed=6, stage="screening",
                 record=json.dumps(dict(fitted, dlnz_aligned_s=None, error_aligned_s="fit failed"))),
        ]
        decisions = dict.fromkeys(gauntlet2.ON, False) | {"aligned_s": True}
        with TemporaryDirectory() as output, mock.patch.object(gauntlet2, "confirmed_pids", return_value={"confirmed"}), \
                mock.patch.dict(gauntlet2.ON, decisions):
            root = Path(output)
            (root / "v2").mkdir()
            pd.DataFrame(detect).to_csv(root / "v2/e2e_v2_detect.csv", index=False)
            pd.DataFrame(screen).to_csv(root / "v2/e2e_v2.csv", index=False)
            rows, summary, _, rejected = score.score_injections(root)

        total = summary.iloc[-1]
        self.assertEqual(total.injected, 9)
        self.assertEqual(total.detection_errored, 1)
        self.assertEqual(total.signal_v2, 7)
        self.assertEqual(total.stage_b_eligible, 7)
        self.assertEqual(total.stage_b_screened, 3)
        self.assertEqual(total.stage_b_pending, 2)
        self.assertEqual(total.stage_b_missing, 1)
        self.assertEqual(total.stage_b_errored, 1)
        self.assertEqual(total.stage_b_no_signal, 1)
        self.assertEqual(total.pass_v2, 1)
        self.assertEqual(total.rejected_v2, 1)
        self.assertEqual(total.errored_v2, 1)
        self.assertEqual(rejected.test.tolist(), ["centroid / background"])
        self.assertIsNone(rows.loc[rows.seed.eq(3), "flags_v2"].item())
