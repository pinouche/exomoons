# screen3.merge fix (2026-12-07)

## The bug

`code/src/exomoons/screen3.merge(m, result, part)` cleared a part's old fields by suffix: every key ending in
`_<part>` with a prefix in (dlnz, cand, error, note, untestable, runs, warn, ran). The `aligned` rerun's refit without
the strongest transit is stored as `dlnz_aligned_drop1` / `runs_aligned_drop1`, so merging `part_drop1.json` erased it.
`c3_cases.load_record` and `run_case` merge part files in sorted order (`part_aligned` before `part_drop1`), so every
case store holding both files lost the value. The `aligned` test then read "unresolved: aligned refit without the
strongest transit missing", and `needs_run` kept rescheduling it. 118 Kepler and 17 TESS stores held both files.
Found on Kepler-359 d (`kepler/k359d/`).

Fix: drop exactly `<prefix>_<part>` (`screen3_merge.patch`). Regression test:
`test_merge_keeps_other_parts_fields_in_any_order` (`test_screen3.patch`). It fails on the old code and passes on the
new; the 14 earlier tests still pass. Run `results_corrected/run.sh tess c3_pytest.py`.

## What was rescored

Every case table was regenerated with the rules it was tabled under: union for `decision_completion` and
`rerun_repro`, frozen v2dec for the rest. The previous tables, code and decision files are in `before/`. Row-level
changes are in `table_changes.csv`.

- Frozen-rule tables (`real_screen`, `controls*`, `inj_test`, `diag_drop*`, `full_k359d`) keep every status, flag and
  pending part. Records regain their `aligned` drop-strongest fields (Kepler real screen 102, TESS 8). Survivors are
  unaffected: none of the 7 has a `part_drop1.json` in its real store, so `candidates_diagnostics.csv` and the report
  are unchanged and were not regenerated.
- `decision_completion` (union): these 7 records were unresolved and are now survivors: TOI-1573.01|6|0.1,
  KOI-1727.01|3|0.45, KOI-1113.02|2|0.45, KOI-1503.01|2|0.45, KOI-1503.01|3|0.25, KOI-1503.01|3|0.45 and
  KOI-1375.01|4|0.25. Two records already rejected lose a redundant "missing" reason.
- `rerun_repro` (union): repro|TOI-4399.01 is now rejected, "moon transit rests on one transit" (aligned drop1 2.61 <
  2.8). Two other checks lose the aligned "missing" reason; they still list the parts the check did not run.
- One more record-only change is not from the fix. In inj|KOI-1375.01|4|0.45, the record's `sig_pandora_gate` changes
  True -> False because the old table was written at 2026-12-03 22:22:18Z with the preliminary calibration. Its
  epoch cutoff was 1e-11; the frozen cutoff 0.0279 gives p = 5.8e-6. The status is rejected both times. The decision
  recomputes channels with its own calibration, so this never reached it.

## Decision replay

`decision_replay.py` runs `c3_rule_decision.main("decide")` with every write redirected to `decision/`.
`decision_comparison.json` holds the comparison with the frozen `rule_decision/decision.json`.

- Same CAL calibration and same rules. v2dec is chosen again, at every bound (determinate).
- CAL moons kept (of 371): v1 32 -> 39, hybrid 31 -> 38, v2dec 61 (unchanged). Kepler moons unresolved under v1 and
  hybrid: 7 -> 1. TESS: 1 -> 0. v2dec minus v1 bounds: [21, 30] -> [21, 23]. Control false moons unchanged:
  v1 72, hybrid 33, v2dec 46.
- The one record still unresolved (inj|KOI-834.01|4|0.25|51882) is unrelated to this fix. Its completion run found
  no signal, but `mission_inputs` keeps its detection-stage row, which then reads unresolved under all three
  configurations. Left as is.

The frozen files still match `FROZEN.txt`: `rules_frozen.json` 776887ac..., `decision.json` 32c6f7e7...,
`calibration_cal.json` 87f77bef....
