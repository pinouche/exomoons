# Kepler-359 d photometry

## What does Quarter 4 contribute?

### Takeaway

The two Quarter 4 events account for a third of the original moon-model fit improvement, and the fixed-shape planet signal is effectively missing at the expected times. The depths of the other two planets do not show a common suppression in the same quarter.

### Cited findings

- In the archived first-pass comparison, Q4 epochs −8 and −7 contribute Δχ² of 8.49 and 6.45, respectively, out of 45.18 total. These are fixed-best-fit gains, rather than decomposed Bayes factors. [First-pass summary](../../results_kepler2_rerun/search/KOI-2092.03/summary.json)
- Each Q4 event has six retained 29.4-minute exposures inside the fitted transit window. There are 16 planet transit epochs with in-transit data. Just one meets the stricter single-transit fit criteria, which include a 5σ depth, coverage and an interior timing/duration solution. The Q4 freely timed and stretched fits return 763 ± 432 and 250 ± 365 ppm, both failing those criteria. [Coverage replay](quarter_coverage.json) · [Individual transit fits](../../results_kepler2_rerun/search/KOI-2092.03/transits.csv) · [Transit fit selection](../../src/exomoons/transit.py)
- Holding the shape and linear timing fixed and fitting a local baseline produces Q4 depths −299 ± 324 and −168 ± 368 ppm. These are unconstrained depth estimates and their negative means represent noise about zero. The inverse-variance weighted mean is −242 ± 243 ppm in Q4, +894 ± 87 ppm over the 14 other events, and +735 ± 198 ppm over three later events on the same CCD output in Q8, Q12 and Q16. The Q4 versus other-event contrast is nominally 4.4σ and Q4 versus same CCD output is nominally 3.1σ, assuming independent reported errors. [Fixed-shape depth replay](fixed_shape_depths.json) · [Method](../../src/exomoons/vet.py)
- The same fixed-shape method gives Kepler-359 b depths of 1,202 ± 238 ppm in Q4 and 1,065 ± 45 elsewhere, and Kepler-359 c depths of 1,513 ± 212 ppm in Q4 and 1,609 ± 70 elsewhere. Their normal depths in Q4 argue against a common aperture problem over the whole quarter, although their transits occur at other times. Q4 is channel 63, module 18 output 3, with CROWDSAP 0.9991 and FLFRCSAP 0.7285. Q8 and Q12 use the same channel and very similar estimated aperture throughput, 0.7282 and 0.7277. [Replayed depths and Q4 header](quarter_coverage.json) · [Q4 light-curve file at MAST](https://archive.stsci.edu/missions/kepler/lightcurves/0066/006696580/kplr006696580-2010078095331_llc.fits)
- Each Q4 event has one raw in-transit cadence with quality bit 128. The Kepler Archive Manual identifies it as a corrected cosmic ray in an optimal-aperture pixel. This flag is outside the pipeline's default exclusion mask. [Q4 light curve at MAST](https://archive.stsci.edu/missions/kepler/lightcurves/0066/006696580/kplr006696580-2010078095331_llc.fits) · [Archive Manual](https://archive.stsci.edu/files/live/sites/mast/files/home/missions-and-data/kepler/_documents/archive_manual.pdf#page=19) · [Quality-mask definition](../../src/exomoons/lc.py)
- Excluding the two marked cadences changes the fixed-template Q4 estimates to −299 ± 324 and −78 ± 409 ppm. The freely timed early Q4 fit moves its centroid 123 min earlier, hits a fit boundary, and has only a 1.77σ depth. The two depth methods are measuring different hypotheses. [Coverage replay including flag sensitivity](quarter_coverage.json) · [Individual transit fits](../../results_kepler2_rerun/search/KOI-2092.03/transits.csv)
- The published pipeline report had a moon-fit ln B of 8.36 before and 4.05 after the quarter-depth refit. The planet-only depth multiplier from the latter fit was 0.245 in Q4 and 0.983–1.030 in every other quarter. The archived best first-look moon has radius ratio 0.02165, the accompanying planet ratio is 0.01944, and the moon radius posterior touches the imposed 0.02169 ceiling. [Archived depth fit](../../results_kepler2_rerun/depth_rerun_survivors.csv) · [First-pass summary](../../results_kepler2_rerun/search/KOI-2092.03/summary.json)

### Inferences

- The shallow Q4 structure is an epoch-specific problem for this planet's ephemeris and transit model. A quarter-wide throughput or dilution explanation is unsupported by the FITS crowding estimate, the other planets and same-channel later measurements.
- The first-pass inferred moon is larger than its fitted planet and at the radius prior ceiling. The two-body fit can absorb a transit-shape or timing discrepancy by changing which modeled body accounts for the observed dips. The photometry does not justify treating these fitted radii as measurements of a moon.

### Gaps

- The cause of the Q4 discrepancy could include local residuals, timing-model errors and short-window noise. The metadata alone cannot identify it or attribute it to the corrected cosmic rays.
- Per-quarter likelihood gains evaluated at selected best fits are a diagnostic. The integrated evidence must be computed with a new likelihood fit after masking data.

## Does independently refitting without Quarter 4 preserve the moon signal?

### Takeaway

The exact leave-Q4-out comparison preserves a modest Bayes-factor preference but still fails the repeated-transit check. The residual support peaks in the final available transit.

### Cited findings

- The control masks all Q4 fit cadences after creating the original fit windows. It compares a planet-only model and a planet-plus-moon model with the same remaining data, finite-exposure sampling, independently floating depths by quarter, and widened planet priors prompted by the archived edge warnings. [Refit script](quarter_refit.py)
- With Q4 excluded, median ln B is 4.396, the five seed values range from 3.563 to 5.276, and the Pandora candidate decision fails. Epoch +8 in Q17 contributes 12.194 of total Δχ²=27.921, or 43.7%. After removing its gain, Δχ²=15.728 falls short of the required 18. [Q4-omitted refit](quarter_omit_q4.json)
- In the matched all-quarter baseline, median ln B is 4.915 and the five values range from 3.927 to 5.904. The candidate check fails. Epoch +1 in Q11 contributes 9.565 of Δχ²=18.611, or 51.4%, with 9.046 remaining. A separate epoch +8 in Q17 contributes 6.990. The reconstructed Q4 depth factors are 0.2509 under the planet-only model and 0.9581 under the moon model. The two Q4 epochs jointly contribute −3.242 in Δχ² at the new posterior-mean depth factors. Marginal likelihood still contains depth-prior and integration-volume effects, so a grouped marginal score is a different quantity. [All-quarter refit](quarter_all_quarters.json)
- In the matched comparison the best fitted moon period changes from 12.940 days to 7.050 days when Q4 is excluded. In both fits the inferred moon's radius ratio is near the prior ceiling of 0.02169 and exceeds the planet's fitted radius ratio. The full fit yields 0.02169 and 0.01942, respectively, and the Q4 omission yields 0.02162 and 0.01535. [All-quarter refit](quarter_all_quarters.json) · [Q4-omitted refit](quarter_omit_q4.json)

### Inferences

- Removing Q4 tests one identified source of apparent signal. It does not distinguish between a real moon and residual time or shape misfit if preferences remain on other epochs.
- The preference persists after Q4 is excluded, so Q4 alone does not explain the complete geometrical fit improvement. Q17's leverage, the radius ceiling and the failed repeated-transit check make the remaining evidence weak for a physical moon.

### Gaps

- The all-quarter replay reproduces the rejection and Q4 depth suppression of the archived fit, whose ln B was 4.049. Its median ln B differs by 0.866 for an unidentified reason. Use the matched new pair for the omission comparison. [Archived depth fit](../../results_kepler2_rerun/depth_rerun_survivors.csv) · [All-quarter refit](quarter_all_quarters.json)
