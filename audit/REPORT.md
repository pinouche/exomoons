# Scientific audit of the exomoon search

18 December 2026 · baseline f5b180b5446cf21df04d3c9c8134f4f57c9c8f67 · local workspace including untracked historical products

**Publication judgment: retain these gauntlets for exploratory triage. Withhold calibrated detection, exclusion and general sensitivity claims.** The most consequential results are a depth veto whose false-rejection probability can approach one for a constant weak planet, timing limits with severe undercoverage, and a mismatch between the screens tested prospectively and the complete screen used to rank candidates. None establishes a new moon or proves that a specific survivor is false.

## Evidence map

* [Findings](FINDINGS.md) contains the 45 entries, including the validation, legacy and upstream registers. C01 and L02 are critical for the affected scientific claims. Some entries describe related mechanisms at different layers. Counts are not independent.
* [Decision matrix](GAUNTLET_MATRIX.md) derives the tests. [Legacy and multi-instrument supplement](LEGACY.md) covers mission rules, control designs and timing. [V2 supplement](V2.md) reproduces calibration, holdout and the separate frozen campaign.
* [Dependencies](DEPENDENCIES.md) distinguishes installed behavior from repository choices. [Experiments](EXPERIMENTS.md) gives commands, controls and saved outputs. [Remediation](REMEDIATION.md) orders fixes and reruns. [Inventory](inventory.tsv) indexes 329 files by hash with Python definitions, branching predicates, environment literals and document sections.

## What was actually executed

The live source and the reports describe several experiments. Keep four separate populations.

|Campaign|Observed result|What it supports|
|---|---|---|
|Reference legacy all2_rerun, kepler2_rerun, corot, jwst|Final injection passes TESS 11/229, Kepler 29/257, CoRoT 6/126, JWST 5/90.|Archived trial fractions on chosen hosts and feasible grid cells. They include baseline-triggering hosts, repeated realizations and different coverage.|
|Root experimental v2 development|Using the installed epoch criterion on archived strong controls removes 57/202, versus 22/31 on the historical subset. The ablation passes include 10 TESS controls without finite aligned_s.|The older panel is reproducible. Its apparent ≥50% removal does not transfer to the expanded selected panel. No unconditional false-positive estimate.|
|Prospective v2 holdout|Kepler 29/29 and TESS 29/31 through gate among strong injections, versus jackknife 29/29 and 22/31. Differential outcomes 22/58 and 19/76 over planned injections.|A host-disjoint test against the audited development lists, assuming the recorded freeze. Only 8 and 9 stars contribute strong trials. Shared tests skipped.|
|results_corrected C3 TEST|Kepler 55/226 on 30 hosts and TESS 20/219 on 44. Two unresolved Kepler cases counted lost. 24 threshold-side discrepancies between published trial evidence and corrected case evidence.|Full-scope historical status tally with inherited negatives. TEST stars had prior development exposure. Different prior, calibration and sample. Do not subtract the legacy rate to estimate an improvement.|

The workspace contains generated products that Git alone cannot recreate. Results were inspected and recomputed selectively. No production search, large control campaign, or archive download was launched. The 28 root tests and 15 additional frozen tests passed. Passing assertions support narrow contracts, such as explicit cancellation handling, and leave the physical and statistical counterexamples intact.

## Runtime path and provenance

1. Catalog and manifest selection use config.py and the mission entry point. lc.load reads normalized photometry with the mission masks. Time translation is arithmetic for TESS/Kepler. CoRoT clock and exposure metadata require separate validation. JWST installs visit-specific overrides globally. ExoClock, CHEOPS and K2 also enter the multi-instrument route.
2. search.star_setup multiplies injected flux and SAP **after** product cleaning, then masks predicted events, estimates trends, searches near the catalog period, fits both impact-parameter starts and reconciles depth products. It may refit every sibling. search.planet_keep removes other predicted transits. Moon room, fit window and priors use the recovered shape, mass and catalog star.
3. analyse_planet builds Pandora windows and uncertainty arrays. Single-epoch fits feed timing and duration, the wing stack uses shifted controls, and a separate fast photodynamic fit competes against a linear planet. Period, mass, nuisance geometry and cadence weighting therefore influence several channels together. Saved per-planet files, ranked rows and later reconstructed contexts do not constitute a single immutable fit.
4. rank.calibrate and select combine timing, duration, stacking and Pandora. rank.vet_all queues quick checks and Pandora reruns. vet.flags plus split_flags or gauntlet2.flags_v2 distinguish global rejection from dropping one channel. rank.combine calls a record surviving if the rejecting list is empty. Optional finalize and individual science scripts add diagnostics. A high-ranked object can lack positive photodynamic evidence.
5. The v2 drivers separately plan, detect, screen, calibrate, generate controls, ablate, score real records and validate. The five-fold replay excludes held-out hosts from noise and cutoff fitting while keeping development-selected switches. The prospective study holds those choices fixed but omits shared checks. The C3 wrapper instead loads results_corrected/code through PYTHONPATH with a search overlay and EXOMOONS_RULES. Its screen3 has explicit unresolved states, separate thresholds and a pooled decision criterion. Its results cannot be reproduced by simply selecting v2 in the root package.

Default root settings are EXOMOONS_RUN=all2_rerun, EXOMOONS_GAUNTLET=v1 and EXOMOONS_DIL=group. EXOMOONS_RESULTS_DIR and EXOMOONS_MANIFEST redirect inputs independently. EXOMOONS_DEPTH_PRIOR and EXOMOONS_DEPTH_CALIBRATION can override widths at call time. EXOMOONS_SEED_MEDIAN defaults on with EXOMOONS_MEDIAN_MARGIN=3 and EXOMOONS_MEDIAN_RUNS=5. Search first look bypasses it. Missing v2 files raise unless EXOMOONS_V2_ALLOW_DEFAULTS=1. EXOMOONS_V2_DECISIONS=0 enables all tests even when archived decisions disable them. The digest covers selected settings, not the inputs. EXOMOONS_V2_DIFF, EXOMOONS_V2_ORDER, E2E_PLAN, E2E_TAG, FPR_* and EXOMOONS_COROT_JUMPS affect drivers. The inventory locates these switches. Use new processes for each environment. Mutable global prior patches are restored on ordinary exceptions but are not general thread isolation. No concurrent corruption was demonstrated.

## How to interpret the evidence

A Bayes factor compares *the specified hypotheses*. Here the moon can repair a restricted planet trajectory, aperture differences, wrong limb intensity or a detrending residual. At ln B=3 the model odds multiplier is about 20.1. Even granting a calibrated B and a hypothetical prior probability .001 in a two-model world, posterior probability would be about .0197. This arithmetic illustrates prior dependence. It does not estimate occurrence. The actual alternative space includes spots, additional planets, blends, wrong clocks and baseline models. Scanning many targets and selecting among channels adds multiplicity. A sum of local tail probabilities estimates expected exceedances only for calibrated nulls. The same data in variants, neighboring stacks, timing and photometry invalidate independent multiplication.

A direct independent batman planet with sinusoidal stellar variability passed Pandora first look in three of three noise draws and zero after oracle trend removal. This is a causal synthetic comparison on one geometry. The GP veto can help, but its parameters are fitted and then fixed. GP failures can pass in root screening. Simultaneously, requiring each shared variant to survive Pandora's jackknife retains a fixed-information veto even under v2. Both false negatives and false positives can rise on different subsets.

The consistency identity is correct pointwise for fixed models. Its selected, fitted residuals have no universal chi-square law. See C04. The calibration fits empirical quantiles among positive injections. A 98% target per eligible statistic is not a family-wide guarantee. TESS alignment alone loses 5/31 strong prospective cases. Both TESS gate losses share TOI-2020.01. No credible exclusion of modest host-specific loss follows from the nominal independent-trial interval. The C3 configuration comparison also accepts deterioration on TESS controls because Kepler gains dominate the pooled comparison.

## Targets where the interpretation could change

The corrected report contains seven survivors. All seven have physical=false and independent_support=false in results_corrected/report/candidates.csv. Those fields describe a best fit and the recorded assessment. They are neither posterior mass integrals nor verified truth. C02 and C09 undermine literal prior-edge and stability labels. In particular a timing-only survivor's incidental moon fit is a poor description of its detecting channel.

|Target|Independent review priority|
|---|---|
|TOI-1267.01 and TOI-1751.01|Timing channels, first-look ln B −2.30 and +0.13. Five controls in 48 each reach the report's strength criterion across paired modes. Refit timing covariance, nearby planets and systematics.|
|TOI-1859.01|Very high ln B with a ~42 g/cm³ best moon. Explicitly compare long-period perturbations and short-arc timing curvature.|
|TOI-2548.01|~102 g/cm³ best moon and extreme detrending spread. Revisit the CHEOPS timing comparison before accepting its refutation.|
|Kepler-288 d, KOI-1332.03|~125 g/cm³, q≈.536. Hold out channel 68 and test Q4/Q8 leverage alongside competing planet timing.|
|Kepler-324 d, KOI-1831.03|ln B≈3.162. C09 independently challenges the stated 1.24 Hill ratio. The local timing audit reports loss after correction. Fit the perturbing system and density jointly.|
|Kepler-90 h, KOI-351.01|Large evidence, ~24 g/cm³ best fit and two comparable control outcomes. Refit interactions and test out-of-transit predictions.|

The legacy Kepler summary reports 20/20 constant planet-only triggers on KOI-1779.02 and 11/20 on KOI-2691.01. The TESS summary reports 20/20 on TOI-4492.01. These are serious first-look alternatives. A selected shifted null cannot yield a posterior probability of false discovery. Equally, zero successes in 24 independent placements would still allow a one-sided 95% upper rate of 1−.05^(1/24)≈11.7%. Reusing a host further limits interpretation.

Other follow-ups read as stress tests. Kepler-359 d has multiple reductions of one data set, a larger fitted companion than planet in the local analysis and no matching free-depth control series in that note. Kepler-404 c needs its near-resonant perturber included. Kepler-167 e has few visits, with spot and overlap degeneracy. See research_notes/*/{validation,dynamics,moons,pipeline,epochs}.md where present. These note-based observations were not independently reproduced as orbital solutions. Kepler-318 c and TOI-162 informed methods and are not blind generalization tests.

## Coverage checklist and remaining limits

|Area|Status|
|---|---|
|README, pyproject, lock, notes, prior review, root source, scripts, tests and saved outputs|Indexed and reviewed by topic. Hash and predicate index includes separate frozen source trees. Targeted human review prioritized inference paths. Some report, visualization and historical branches have only index-level coverage.|
|Legacy, v2, C3 and multi-instrument rules|Traced core paths, compared enabled rules, independently replayed selected tables, calibration, timing and missingness. No exhaustive execution of all combinations, multiprocessing schedules or interrupted filesystem states.|
|Installed astronomy stack|Inspected runtime functions and private layout, tested selected numerical kernels. Upstream issue, paper and release checks selective. Compiled native code, every dependency revision and every prior combination remain unaudited.|
|Numerical adversaries|Independent transit, moon geometry, weighted lens, covariance, spot, trend, timing, masks, boundary, stale-state and sparse tests. No full independent N-body injection-recovery survey or new pixel/ground/RV reduction.|
|Provenance|Root source and existing results preserved. Claims about historic run order and blind freezes rely partly on archived metadata. No cryptographic proof of pre-registration, no complete raw-file hash audit or independent replication of all reported fits.|

## Executive answers

1. **Trust** — suitable for prioritizing reanalysis. The data do not establish calibrated discovery or exclusion.
2. **Most dangerous losses** — sorted weak depths, fixed jackknife and drop fits, alignment of a genuine wobble, context and narrow physical support.
3. **Most dangerous escapes** — masked stellar variability, perturbed planets, repeatable shape errors, unmodeled contamination and missing required fits.
4. **Upstream risks** — Pandora fast sampling and retry, fixed GP, contact and density support, ingress and mutual overlap. Wotan cannot reconstruct a hidden stellar trend.
5. **Rates** — reproducible as limited cohort counts. No survey-wide completeness, false-positive rate or 98% joint retention demonstrated.
6. **Recompute** — timing exclusions, C3 evidence joins and calibration, incomplete differential screens, vulnerable depth and optimization cases, then full controls and recovery after model changes.
7. **Top ten** — explicit outcomes, immutable designs, timing covariance, depth null, evidence numerics, physical priors, full selection calibration, stronger planet nulls, validated photometry, untouched prospective validation. See [ordered plan](REMEDIATION.md).
8. **Unknown** — actual moons missed, purity of survivors, prevalence of nonstationary artifacts, and the change in rankings and sensitivity after all corrections. The current evidence cannot determine these quantities.
