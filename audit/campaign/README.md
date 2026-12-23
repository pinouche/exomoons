# Post-repair campaign

Started 18 December 2026 on commit `387a0b81d55b35452c621ec9d6f18248791f6a57`. Independent review was waived. The working directory is [validation_387a0b8](../../validation_387a0b8), deliberately ignored by Git. It contains an archive of tracked source, an additional local source snapshot including ignored scripts, installed distribution versions, input hashes, logs, checkpoints and outputs. No historical products are replaced. Each worker uses the project virtual environment and clears inherited EXOMOONS overrides. Jobs execute from the live checkout. Keep source and raw inputs stable for the whole run. The seals include light curve contents for the 285 TESS and 295 Kepler stars in the target, development and prospective sets. Seals were taken during the initial run and are rechecked before prospective fitting. They do not fingerprint every multi-instrument product.

Run from repository root to inspect progress without opening prospective trial outcomes.

```sh
.venv/bin/python -B audit/campaign/status.py
(cd validation_387a0b8 && shasum -a 256 -c SHA256SUMS)
```

## Sample size amendment, 20 December 2026

The requested fixed endpoint is 300 prospective placements per treatment and mission. Use the first three complete rounds of the frozen host order. Every star contributes three placements. The counts are 900 trial records per mission and 1,800 overall. All 1,000 development placements per mission remain scheduled. There is no adaptive extension based on outcomes.

This change came after Kepler validation started. Ten Kepler records existed, all within the selected prefix. The selection used only the original plan order and file names. Two interrupted fits restart from the last saved treatment. The old Kepler advance.log ends in an intentional termination. The new log is advance_300.log. The TESS supervisor loads the new runner after calibration.

The original plans and seals stay intact. Each amendment_300.json binds the selected rows to the original plan and any prior protocol. The new runner verifies the original Kepler protocol against original_campaign before reusing checkpoints. Results use protocol_300.json, placements_300.csv and rates_300.csv. The finite sample bound for zero observed passes on 100 independent stars is 2.95% for any pass over three placements. A 0.99% per-placement bound would assume independent placements.

The [separate cosine safeguard and timing experiments](../../reports/Transit%20robustness%20validation.md) are excluded from this version. All trials use the original screening implementation. Performance estimates cannot be transferred to that revised build.

## Interpretation

* Target lists are the union of 158 earlier depth excursions above 5, 19 optimizer failures, seven corrected-campaign survivors and high-evidence shared reruns with negative candidate votes in the v2 real-record tables. There are 95 TESS and 124 Kepler targets after overlaps. This is a risk-selected series. It cannot measure population rates or reveal all lost candidates. Target follow-up retains inherited calibration, context, depth priors and decision switches. The separate depth-only replay uses archived epochs, geometry and beta. Compare only the depth statistic there.
* Multi-instrument fits reuse earlier single-instrument products. Compare identical keys only. A missing phase-independent bound leaves mass exclusion unresolved. Existing per-instrument evidence, fitted masses and photometric products remain conditional inputs.
* Synthetic tests use circular projected motion with a barycentric wobble, explicit overlapping disk arcs integrated on 256 stellar rings, quadratic limb darkening and nine exposure midpoints. Recovery uses the repository planet fitter and Pandora from the fitted geometry onward. The spot fixture is a synthetic positive anomaly with stellar modulation. The nominal moon has 7 Earth masses and radius 0.029 stellar radii, period 1.31 days around a 100 Earth-mass planet transiting every ten days. The small moon has 1 Earth mass, radius 0.00916 stellar radii and period 0.67 days. Locked and near-locked periods are 1 and 1.002 days. Each fixture uses one realization. The one-precise-epoch fixture increases noise sixfold outside one transit. This is an independent forward-model stress test, without the catalog and full instrument vetting layers.
* Development calibration uses 1,000 shifted moon placements per mission, on 93 TESS and 77 Kepler historically quiet confirmed hosts. Timing scale fits use the repaired single-star reference selection on their unshifted searches. Legacy jackknife rules stay fixed. V2 noise parameters and quantiles use development injections reaching ln B ≥ 3. Only the epoch gate and aligned_s are enabled among optional tests. The 98% fitting target applies separately to testable statistics. The historical 5% loss criterion has not been validated. No claim of independently learned v1 thresholds is intended.
* The original reserved.json is superseded by prospective.json. Design excludes known prior v2 development and holdout stars, corrected-campaign test and control lists, and the targeted follow-ups by stellar identifier. A second filter rejects prospective hosts within ten arcseconds of the excluded pool or previously reserved positions across both missions. This replaced one Kepler and seven TESS hosts. This controls known reuse within these lists. It cannot establish that the stars have never been inspected. Inherited depth priors and quiet-host selection use earlier archive information.
* Each mission has 100 prospective stars and three paired placements per star. Moon radii cycle over geometrically eligible 2, 3, 4 and 6 Earth radii at 0.10, 0.25 or 0.45 Hill radii. Eligibility uses historical fits, a 0.7 planet-radius cap and a minimum 2.5 planet radii of separation. Record support under new priors, including failures. No population weights or claim of long-term stability. Moon and constant-planet signals share a shifted linear ephemeris. The additional transit-matched control copies measured timing, duration and depth variation. All three share placement and sampler seed. These forward models share Pandora with recovery. Synthetic tests address a subset of shared-model risks.
* The prospective comparison uses the full union of required fits on triggers. V1 uses legacy channel votes. V2 uses the recalibrated consistency gate and aligned_s. The experimental hybrid feeds the v2 gate into legacy vetoes and marks untestable consistency explicitly. This is a new operational definition, not an exact replay of C3. Report all-channel survival separately from Pandora triggering and recovered parameters. A surviving auxiliary signal alone does not establish a recovered moon.
* Training must complete without recorded execution errors. The preflight requires at least 20 timing references, 50 testable epoch statistics across at least 20 hosts, matching input hashes and a successful development pilot. These are engineering minima chosen for this campaign. They do not establish precision in a 2% tail. Protocol hashes bind the fit, switches, code and plan. Workers know the injection treatment. Blinding here means withholding aggregate results until every scheduled job has a record. No outcome-dependent tuning or replacement of failed hosts.
* Rates use all 300 planned placements per treatment. Lower and upper bounds assign unresolved trials to failure or success. Percentile intervals resample 100 stars in paired blocks 10,000 times and are omitted for degenerate samples. The one-sided exact upper bound concerns the chance of any observed pass on a star across three placements under independent exchangeable stars. Compare treatments separately. Do not pool instruments or interpret repeated phases as independent stars.
* Rule adoption, archive-wide search including negatives and survivor characterization remain gated on evaluating calibration support, unresolved cases, uncertainty, control contamination and stability across seeds. No automatic rule selection or archive launch. A noisy or uninformative comparison may require a new independent sample.

## Execution and restart

Use one writer per stage. Restart after confirming prior workers have stopped, preserving logs. The initialized input snapshots are required. The design and split scripts create new files exclusively and are not restart commands. For a fresh campaign use a different output root and fresh input copies. The three priority searches used run.py with the mission followed by planet identifiers. If interrupted before summary generation, repeat only missing identifiers. The target workers wait up to two hours for those files. Training, target and paired workers checkpoint individual products. Check error logs separately. Training records containing errors are retained and block advancement. Multi-instrument replication saves its table at the end and must be repeated if interrupted.

```sh
export NUMBA_CACHE_DIR=/tmp/exo-tests MPLCONFIGDIR=/tmp/exo-tests
export OPENBLAS_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
# Substitute kepler for tess for the second mission.
m=tess
.venv/bin/python -B audit/campaign/seal.py "$m"
.venv/bin/python -B audit/campaign/check.py "$m"
.venv/bin/python -Bu audit/campaign/target.py "$m" all 4
.venv/bin/python -Bu audit/campaign/depth.py "$m"
.venv/bin/python -Bu audit/campaign/train.py "$m" 2
.venv/bin/python -Bu audit/campaign/pilot.py tess
.venv/bin/python -Bu audit/campaign/advance.py "$m"
# Separate independent stages
.venv/bin/python -Bu audit/campaign/run.py multi
.venv/bin/python -B audit/campaign/compare.py
.venv/bin/python -Bu audit/campaign/synthetic.py tess
.venv/bin/python -Bu audit/campaign/align.py tess
```

The advance workers wait for the training fit and pilot, then run validation and scoring. The multi worker waits for the replication log and table before comparing. If a parent shell or machine stops, these are local processes with no automatic service restart. Check progress before resuming.
