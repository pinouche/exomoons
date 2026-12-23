# Shared validation work, 20 December 2026

This execution amendment replaces the two independently sampled runs described in [the paired protocol](../paired_robustness/README.md). It retains the signed-off 300 placements in each of three treatments per mission. It changes computational reuse and scheduling. There are no changes to the light curve inputs, priors, nested sampling budgets, seed schedule, decision thresholds or planned denominators. No prospective outcomes were opened for tuning. Ten Kepler baseline and six Kepler companion records were already present when switching, with neither arm complete. Retain them. Interrupted in-memory fits restart from the last complete treatment.

## Execution

* The baseline worker runs the original campaign job, including the original evaluate function. On a Pandora trigger it persists the exact retained times, sector labels, cadences, flux, geometry, mass inputs and prior warnings needed for cosine and timing in a separate NPZ. The window is published atomically before the baseline record. A failed window write stops the worker. Loading disables pickle. Trial identity includes mission directory, placement and treatment.
* The isolated companion build verifies its own inputs and waits for baseline records. A successful placement without a Pandora trigger has no changed fit to run. The same outcomes are used in both arms. On a Pandora trigger the worker first checks that re-scoring the unchanged record reproduces all three baseline screens. Then it discards all original cosine fields, reruns the guarded cosine from the retained data, recomputes votes and fits the flexible-timing diagnostic separately. Timing still runs for every Pandora trigger even if a different check already vetoed the signal. Missing diagnostic records, pre-switch triggers without windows and score mismatches use the full independent replay.
* Companion records with shared calculations contain shared_sha256 for their source. Common-fit agreement on shared trials is by construction. Do not interpret that agreement as an independent replication or as a sampler convergence test. The paired comparison still measures the effect of the changed fits. Check for other differences in independently run pairs. As before, all 900 records per arm and mission are required before the paired report.
* All three treatments are individually scheduled, so one slow moon fit cannot block the controls for the same placement. The original host light curves are shared and read-only. Each process runs one numerical thread. The two mission pools can use up to 13 concurrent validation workers. TESS starts only after its development fit and original readiness checks. Completion of a worker pool triggers the original scoring scripts.
* Development host search products recorded median first-look CPU times of 48.25 seconds on 77 Kepler hosts and 55.66 seconds on 91 TESS hosts with recorded timings. Maxima were 288 and 4,755 seconds. These are workload indicators. There is no measured end-to-end speedup yet.

## Checks and monitoring

Both missions reproduced all saved rejection lists in the 163 completed exploratory screens under v1 and v2. KOI-94.03 and TOI-139.01 gave array-identical original and restored timing and cosine likelihood inputs including sample times, inverse variances, flux, window masks and groups. A mock intervention tested replacing a passing cosine fit with a failing one without changing the saved baseline. These checks do not prove numerical equivalence for every target.

```sh
.venv/bin/python -B audit/fast_pair/status.py
tail -n 4 validation_387a0b8/shared/*.log
```

## Restart after interruption

Keep the original baseline and companion protocols and current checkout intact. Use the same virtual environment. Never start the older schedulers alongside these workers. Check the logs and active processes first. Each pool holds its own lock. Start only missing pools. The local processes have no automatic machine restart.

```sh
export NUMBA_CACHE_DIR=/tmp/exo-tests MPLCONFIGDIR=/tmp/exo-tests
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1
for m in kepler tess; do
  .venv/bin/python -B audit/fast_pair/check.py "$m" guard || exit 1
  n=4
  if [ "$m" = kepler ]; then n=5; fi
  .venv/bin/python -Bu audit/fast_pair/launch.py "$m" baseline "$n" >> "validation_387a0b8/shared/$m-baseline.log" 2>&1 &
  .venv/bin/python -Bu audit/fast_pair/launch.py "$m" guard 2 >> "validation_387a0b8/shared/$m-guard.log" 2>&1 &
done
wait
```
