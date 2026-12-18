# Post-audit repairs and validation

The audit in [REPORT.md](REPORT.md) and [FINDINGS.md](FINDINGS.md) describes the pre-change baseline. This follow-up covers the root implementation. Historical products, the C3 snapshot and installed dependencies remain unchanged. The new implementation is **experimental**. No full survey rerun, independent validation or revised population sensitivity estimate was produced.

## Consequences for real targets

I remeasured depths on the seven sole-veto cases using local photometry, the new first pass and exposure integration, retaining the archived geometry, timing solution, coverage and beta. Epoch counts matched the archived counts. Changes can reflect the preprocessing as well as the statistic. Each score is in nominal Gaussian units. The decision threshold remains strictly greater than 5.

| Target | Epochs | Archived score | Revised score | Depth objection |
|---|---:|---:|---:|---|
| TOI-139.01 | 11 | 6.87 | 3.58 | Cleared |
| TOI-4505.01 | 43 | 7.03 | 2.86 | Cleared |
| KOI-3444.01 | 91 | 7.51 | 1.43 | Cleared |
| TOI-5743.01 | 11 | 7.08 | 8.90 | Remains |
| TOI-6973.01 | 6 | 7.93 | 7.47 | Remains |
| TOI-5207.01 | 6 | 7.74 | 6.39 | Remains |
| KOI-1209.01 | 5 | 13.66 | 12.10 | Remains |

All three cleared targets need fresh fits and complete vetting. No new survivor is established. With identical independent Gaussian errors, mean depth twice the error and 10,000 trials per size, the original lower-half test alone rejected 0, 82, 4,783 and 10,000 trials at 20, 80, 160 and 320 epochs. The replacement rejected zero at each size, including both directions. These sample sizes cannot establish a five-sigma tail.

[Timing comparison](postfix/timing_comparison.csv) contains 1,774 archived instrument holdouts. At p < 0.01, 110 previous flags cleared and 102 new flags appeared. All decisions agreed with a separate weighted RSS calculation. Centering the ephemeris fit reduced maximum absolute p disagreement from 0.00624 to 0.000000616. The equal-error Gaussian jitter inversion returned coverage 0.95 to within 1e-8 for 3, 4, 5, 10 and 20 times. This checks algebra under known variances. It does not validate real timing error estimates.

Of 24 previous mass exclusions, 7 remain, 14 clear and 3 lack a phase-independent limit under the new model. [Mass comparison](postfix/mass_comparison.csv) covers the subset with at least three independent epoch numbers. The larger validation script also counts sparse cases. Testability is required to interpret the exclusion boolean. The conditional limits assume fixed period, orientation, circular motion and calibrated independent errors. Uncertain aliases, stellar mass, clocks and the original photometry fit still matter.

## Coverage by audit ID

| IDs | Changes and remaining limits |
|---|---|
| C01, C12 | Depth contrasts use disjoint inverse-variance weighted means A and B. The excess score is (A − 1.49 B) / sqrt(var A + 1.49² var B). Reverse for a deficit. Bonferroni covers both directions across single epochs and eligible sector groups in each call. The separate good-fit and all-covered samples and other depth tests still need joint calibration. Missing centroid follow-up no longer supplies an infinite slope. |
| C02, C06, C16 | Retained independent boxes defined by nominal planet parameters. This allows binary-like mass ratios up to one. The radius prior starts at zero for both widths. Injection diagnostics compare truth to actual first-look box limits and retain median-to-truth ratios where available. TTV and velocity TDV use peak circular envelopes at q=1. The Roche and prograde preselection, nominal depth gain, grazing, eccentricity, impact-parameter TDV and long-term stability remain population assumptions. |
| C03, V03, V04, L08 | Shared v2 reruns use finite ln B ≥ 3. V1 keeps the jackknife vote. Full and differential scoring check their required measurements, explicit inapplicability, failures and cancellation. Incomplete results cannot establish survival. Missing timing for alignment is explicit. Detection errors propagate separately from physical cuts. Archived differential replay with reference switches kept 69 Kepler and 68 TESS injection records and 39 TESS controls. Shared fits are absent from this comparison. |
| C04, C13, C14 | Epoch/group pairs retain double precision. Invalid or missing required statistics cannot pass. Alignment variance subtracts fitted rank and uses a weighted projection trace, with separate TDV noise calibration. The frequency scan, prior selection and time warp remain conditional. The 4E variance applies to fixed templates with known independent noise. Recalibrate on fitted, selected examples. |
| C05, C10 | Failed global optimizations are discarded. Single-transit and visit fits require convergence and a usable Jacobian. Profile grids vary time and stretch jointly and refit the bounded depth and baseline. Off-grid modes and poorly identified global geometry still need dedicated validation. |
| C07, L05, V07, V08 | Search products stage sidecars and publish the summary last. Empty replacements clear stale sidecars. Search resume checks raw inputs, code, configuration and saved summary. Vetting checks geometry. Multi-instrument runs refit historical evidence. Trial queues filter current keys and check design, modes and summaries. New prospective protocols fingerprint raw files and the lockfile and distinguish generating and evaluating code. Historical unbound products remain archival. Ordinary experiment resumes depend on current search products and do not all rehash raw data. Concurrent writers, all derived caches, streaming merges and bitwise reproducibility across platforms are not guaranteed. |
| C08, D02, D04, D05, D09 | The Pandora 2.1 adapter computes a safe lower contact period from minimum radii and maximum mass and restores the original uniform density. It checks raw collapse before adding the tail, reports retries and uses evidence-weighted delta-method errors with one shared planet fit. For excluded fraction F and retained density probability C, B = F + mean(Zraw) / (C Zplanet). This assumes the planet likelihood is independent of the capped moon parameters and stellar radius at fixed dimensionless geometry. Near-threshold screening repeats symmetrically and saves seed spread. The priors still condition on the data. Missed modes, retry selection and fixed GP hyperparameters can invalidate formal errors. Full sampler construction was tested, full-budget convergence was not. |
| C11, D07, C15 | Midpoint integration uses spacing ≤60 seconds, including long exposures and refits. Mixed lengths use a common Pandora factor with individual widths. Conflicting equal-error duplicate samples are dropped in the common loader. This cannot establish the true instrument exposure profile or resolve every special loader. |
| C09, V09–V12 | [Separate C3 exports](postfix/reconciled/) distinguish current case evidence, historical quantities and stored negatives. Hill labels use period ratios with explicit pair and planet mass conventions. Equal-host Hoeffding intervals avoid zero-width boundary estimates. The separate decision replay fits original eligible stage A before follow-up, then evaluates paired bounds by mission. The frozen campaign itself remains untouched. |
| V01, V02, V05 | Ablation uses a fixed development file list, checks duplicate placements and reports missing records. New prospective protocols request full v2 screening, report unresolved bounds and retain differential scores separately. Host means include a conservative 95% independent-host Hoeffding interval of half-width sqrt(log(40)/(2H)), clipped to [0,1]. Previous trial intervals assume independence. The retrospective switches and aligned_s exception have no demonstrated 5% guarantee. No switches were tuned on the replay results. |
| L01–L03, L07 | Joint timing uses the incremental residual sum with the training ephemeris covariance, inverts the lower chi-square tail for Gaussian jitter, and bounds both quadratures of a fixed-frequency sinusoid after projecting out the ephemeris. The mass conversion includes the moon mass. Phase lock can leave no upper limit. Replication combines wing photometry with timing to avoid counting the central transit twice. Shared fitted ephemerides, detrending covariance and parameter uncertainty remain unresolved. |
| L04 | CoRoT products expose the unverified DATEHEL convention and mixed sampling. No clock shift was guessed. Validate release-specific timestamps before using them for joint timing. |
| L06 | Legacy summaries check incomplete attempts, stratify baseline triggers and show host counts. Ratios of inferred parameters to injected values are diagnostics. Recovery still means conditional screening on cleaned photometry. Detector-level dilution, independent injection models, upstream completeness and alias-aware physical recovery remain open. |
| D01, D03, D06, D08 | Open scientific limitations. The fixed-kernel GP and ordinary detrending can disagree. Structured variability, chord approximation and large-moon mutual occultation require independent model comparison. No changes were made to installed Pandora. |

## Numerical and reporting checks

* A 65,536-point scrambled Sobol integral of Pandora’s transformed prior plus the analytic tail gave 0.999916 on constant likelihood. The contact fraction was 0.015400. The normalized cap calculation is separately tested with a synthetic constant integral.
* Against 501 instantaneous batman midpoints, peak integration errors were 4.03, 2.18, 1.71 and 0.64 ppm for 120, 200, 600 and 1,765 s in one geometry. This measures integration error only.
* A synthetic three-transit planet generated with batman and evaluated by v2 retained three good epochs and yielded ln B = 0.436 ± 0.786. A separate box-transit smoke test returned finite evidence for standard, capped, free-depth and fixed GP paths. Neither measures survey false-positive rates.
* C3 reconciliation found 21 Kepler and 3 TESS threshold crossings between historical and case evidence. The archived status totals remain 55 of 226 and 20 of 219. Recorded injection geometry from the original run is labeled historical. Case-specific geometry missing from the archive was not inferred.
* Restoring all eligible CAL stage-A trials gives 61 strong Kepler and 62 strong TESS injections. Under the historical scoring implementation with this calibration, v2dec retains 21–25 fewer Kepler controls than v1 and 3–14 more TESS controls. It fails the TESS no-increase criterion. These are counts on selected development panels, with bounds for unresolved outcomes. They differ from the original frozen-calibration comparison. Do not pool missions to approve a switch.

## Reproduction from the repository root

Use the locked environment. The timing check refreshes only the two audit comparison CSVs. The reconciliation command requires a fresh destination.

```sh
.venv/bin/python -B -m unittest discover -v
.venv/bin/python -B audit/postfix/quadrature.py
.venv/bin/python -B audit/postfix/sampler.py
EXOMOONS_GAUNTLET=v2 .venv/bin/python -B audit/postfix/pipeline.py
.venv/bin/python -B audit/postfix/validation.py
.venv/bin/python -B audit/postfix/check_timing.py
.venv/bin/python -B audit/reproducers/legacy_timing.py
.venv/bin/python -B audit/reproducers/edges.py
for run in kepler2_rerun all2_rerun; do
  EXOMOONS_RUN=$run .venv/bin/python -B audit/postfix/depth_replay.py
  EXOMOONS_RUN=$run .venv/bin/python -B scripts/gauntlet_v2_ablation.py
done
.venv/bin/python -B audit/postfix/reconcile.py "$(mktemp -d)/reconciled"
.venv/bin/python -B audit/postfix/decision.py
PYTHONPATH=results_corrected/code/src:results_corrected/code/scripts EXOMOONS_ROOT=$PWD EXOMOONS_RULES=$PWD/results_corrected/rules_frozen.json .venv/bin/python -B -m unittest discover -s results_corrected/code/tests -p test_screen3.py
```

The root suite passed 46 tests. The frozen C3 suite passed 15 tests. The results describe this workspace and available data only.

## Release sequence

1. Preserve the baseline. Use a new result directory for every mission. Rebuild search products including negatives, prior-edge cases, the three newly cleared depth flags and previously failed fits. Recompute multi-instrument timing, replication and mass tables.
2. Train thresholds and noise scales on development hosts only. Bind the new calibration SHA-256, run and mission to an explicitly chosen decision file. Rebuild both control treatments and full screens. Validate injected parameter support and report all missing outcomes.
3. Freeze a new plan on untouched hosts. Exclude prior holdout stars and all siblings from any future claim of independent validation. Evaluate actual shared checks, compare by mission and obtain independent follow-up. The published rates and rankings cannot be transferred to the changed methods.
