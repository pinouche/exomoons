# Paired cosine and timing comparison

Started 20 December 2026. The baseline continues under its [300-placement amendment](../campaign/README.md). The new comparison was specified after baseline processing started. No prospective trial outcomes were opened to design it. Treat this as a paired follow-up on the same hosts. A rule selected using these data would still need independent validation.

## Design

For each mission, repeat the original 300 placements in each of the moon, constant-planet and transit-matched treatments. Keep the 100 hosts, phase shifts, geometry, injection seeds, search seeds, calibration, three screening rules and baseline host products fixed. The original host fits and photometry are read-only inputs. Wait for the mission's baseline protocol and all host products before starting. The companion process checks the input seal and uses a separate results directory and protocol. It imports the baseline campaign drivers and the [patched library](../../research_notes/transit_robustness/README.md). It regenerates the shifted observations, first look and all applicable reruns from scratch. No old vote cache is used.

1. **Baseline** uses the original screening record.
2. **Guard** reruns the same screen with the isolated cosine safeguard. It excludes epochs with unbracketed masked points at segment edges. Inadequate support is untestable. This step does not apply the separate matched-reductions or good-timing-only diagnostics.
3. **Guard with timing** is an exploratory additional requirement. For cases triggering Pandora under either detection rule, fit independent uniform delays within ±0.1 transit durations in both the planet and planet-plus-moon hypotheses. Use the isolated implementation's fixed timing sampler seed 1 and recall 0.95 across all arms. The injection and first-look seeds still follow the placement. Measure the effect of requiring timing-flexible ln B ≥ 3 on passing screens with a Pandora trigger, including simultaneous auxiliary triggers. Keep auxiliary-only passes unchanged. Preserve missing and failed timing fits as unresolved on applicable passes. This threshold is a sensitivity analysis and has no effect on the frozen campaign's decisions.

Both screens must have all 900 records per mission before paired scoring. The scorer verifies placement identity. It reports 27 comparisons per mission across three treatments, three rule sets and three pairwise contrasts. Positive differences indicate additional passes, desirable for recovery and undesirable for controls. A pass denotes all-channel screening survival. It does not certify recovery of the injected parameters. Check trigger fields, timing error and evidence spread, unresolved counts and changes outside cosine before attributing differences to either intervention. The primary difference counts unresolved trials as nonpasses and includes worst- and best-case bounds. Gains and losses count only resolved switches. Interval estimates use 10,000 paired resamples of 100 whole stars and are omitted for constant host differences. They are descriptive and unadjusted for multiplicity.

## Operations

Start from the repository root. Each local worker pool locks its own mission, checkpoints per treatment, and waits for the baseline before comparison. Resume with the same commands if the machine stops. A changing protocol or input hash stops the job. Inspect the logs for exceptions. A baseline failure may leave a companion waiting.

```sh
export NUMBA_CACHE_DIR=/tmp/exo-tests MPLCONFIGDIR=/tmp/exo-tests
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
.venv/bin/python research_notes/transit_robustness/build.py
for m in kepler tess; do
  .venv/bin/python -B audit/paired_robustness/check.py "$m" || exit 1
  .venv/bin/python -Bu audit/paired_robustness/replay.py "$m" 3 >> "validation_387a0b8/robustness/$m.log" 2>&1 &
done
wait
```

[Local output](../../validation_387a0b8/robustness) contains mission logs, isolated test output, protocols, trial checkpoints, and eventually each mission's paired.csv and comparison.csv. For blinded progress use the logs or count filenames under results. The 56 isolated tests passed. The scorer also passed a dummy-file exercise covering the incomplete-run guard, 2,700 paired rule records and 27 summaries.
