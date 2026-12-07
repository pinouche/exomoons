# results_corrected: commands

All commands run from the repository root. Every command goes through `results_corrected/run.sh`, which sets:

- `EXOMOONS_RUN` (all2_rerun for tess, kepler2_rerun for kepler), `EXOMOONS_ROOT`, and `PYTHONPATH` (the frozen code in `results_corrected/code`).
- The search overlay (`results_corrected/<mission>/search`) and the frozen calibration and decision inputs.
- The rules file (`EXOMOONS_RULES=results_corrected/rules_frozen.json`) and seed median (5 runs, margin 3).
- Single-threaded numerical libraries.

It also appends each command to `logs/commands.log`. Every step is resumable: rerunning a command skips the work already stored.

```sh
# 0. tests (no data needed)
results_corrected/run.sh tess c3_pytest.py

# 1. search: exact reproduction check, then the planets whose planet-mass prior changed (8-14 R_earth, no measured mass)
results_corrected/run.sh tess   c3_research.py repro 2 ; results_corrected/run.sh tess   c3_repro_exact.py
results_corrected/run.sh tess   c3_research.py redo 2
results_corrected/run.sh kepler c3_research.py repro 2 ; results_corrected/run.sh kepler c3_research.py redo 2

# 2. rule decision (calibration evidence only), its completion cases, then freeze
results_corrected/run.sh tess c3_rule_decision.py completion
results_corrected/run.sh tess   c3_cases.py run decision_completion 4 --rules union
results_corrected/run.sh kepler c3_cases.py run decision_completion 4 --rules union
results_corrected/run.sh tess   c3_cases.py table decision_completion --rules union
results_corrected/run.sh kepler c3_cases.py table decision_completion --rules union
results_corrected/run.sh tess c3_rule_decision.py decide          # writes rules_frozen.json

# 3. real confirmed planets: case list, check that stored reruns reproduce, reuse the valid ones, screen
results_corrected/run.sh MISSION c3_real.py cases
results_corrected/run.sh MISSION c3_real.py repro ; results_corrected/run.sh MISSION c3_cases.py run rerun_repro 3 --rules union
results_corrected/run.sh MISSION c3_cases.py table rerun_repro --rules union ; results_corrected/run.sh MISSION c3_real.py repro-check
results_corrected/run.sh MISSION c3_real.py seed
results_corrected/run.sh MISSION c3_cases.py run real_screen 8 ; results_corrected/run.sh MISSION c3_cases.py table real_screen
results_corrected/run.sh MISSION c3_survivors.py

# 4. per-candidate planet-only controls (24 constant + 24 transit-matched placements, seeds 7000-7023)
results_corrected/run.sh MISSION c3_controls.py cases PID [PID ...]
results_corrected/run.sh MISSION c3_cases.py run controls 8 ; results_corrected/run.sh MISSION c3_cases.py table controls
results_corrected/run.sh MISSION c3_controls.py table

# 5. held-out injections (TEST hosts) under the frozen rules
results_corrected/run.sh MISSION c3_injections.py reconcile
results_corrected/run.sh MISSION c3_injections.py cases
results_corrected/run.sh MISSION c3_cases.py run inj_test 8 ; results_corrected/run.sh MISSION c3_cases.py table inj_test
results_corrected/run.sh MISSION c3_injections.py recovery

# 6. independent data: validation of the replication statistic, then predictions for the candidates
results_corrected/run.sh tess c3_replicate_validate.py 60

# 6b. per-survivor diagnostics. Drop-strongest-transit refits: a case file with one row per survivor
#     (case_id diag|PID, kind real, parts "drop1,drop2,aligned", stop never), e.g. kepler/cases/diag_drop_c.csv
results_corrected/run.sh MISSION c3_cases.py run diag_drop 2 ; results_corrected/run.sh MISSION c3_cases.py table diag_drop
#     timing models, leave-one-transit-out prediction, minimum moon mass from the timing excess -> MISSION/timing_tests.csv
results_corrected/run.sh tess c3_timing.py TOI-1859.01 TOI-1267.01 TOI-1751.01
results_corrected/run.sh kepler c3_timing.py KOI-1332.03
#     re-search with the timing removed (measured and quadratic warps, sampler seeds 1-5) -> MISSION/detime/PID.csv
results_corrected/run.sh tess c3_detime.py TOI-1859.01 5
results_corrected/run.sh kepler c3_detime.py KOI-1332.03 5 ; results_corrected/run.sh kepler c3_detime.py KOI-351.01 5
#     photometric sinusoidal-TTV model in the Pandora likelihood -> MISSION/ttvphot.csv
results_corrected/run.sh kepler c3_ttvphot.py KOI-1831.03
#     independent data: predictions and replication -> MISSION/independent_predictions.csv
results_corrected/run.sh tess c3_predict.py TOI-1859.01 TOI-1267.01 TOI-1751.01 ; results_corrected/run.sh tess c3_predict.py TOI-2548.01
results_corrected/run.sh kepler c3_predict.py KOI-1332.03 KOI-1831.03 KOI-351.01

# 7. report: machine-readable tables, then the page (text.json and annotations.json hold the written judgements)
results_corrected/run.sh tess c3_report.py      # report/candidates.csv, named_targets.csv, summary.json
results_corrected/run.sh tess c3_page.py        # report/index.html

# 8. manifest (code revision, dependencies, seeds, case-set status, output hashes; code/FROZEN_vs_HEAD.patch)
results_corrected/run.sh tess c3_manifest.py
```

~~Left unresolved on purpose: 7 decision-completion records (1 TESS, 6 Kepler) and 2 TESS reproduction checks wait
only on the v1 'aligned' rerun, which the frozen rules do not use.~~ Corrected 2026-12-07 (`mergefix/README.md`): those
records had run 'aligned'. `screen3.merge` erased its refit without the strongest transit whenever `part_drop1.json`
was merged after it. With `merge` fixed and the tables regenerated, all 7 records are survivors under v1/hybrid/union,
and repro|TOI-4399.01 is rejected (2.61 < 2.8). Frozen-rule (v2dec) verdicts are unchanged. The decision replay
(`mergefix/decision/`, written outside `rule_decision/`) chooses v2dec again at every bound, with the same calibration
and rules. The frozen `decision.json`, `calibration_cal.json` and `rules_frozen.json` were not rewritten.
Never rerun `c3_rule_decision.py` in place: every mode rewrites `calibration_cal.json`. Use
`results_corrected/run.sh tess results_corrected/mergefix/decision_replay.py`.

MISSION is `tess` or `kepler`.
