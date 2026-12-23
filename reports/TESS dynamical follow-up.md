# TESS dynamical follow-up of HD 56414 b and TOI-1437 b

**Neither system qualifies for Track B on these tests.** HD 56414 b merits a timing-extraction audit. Deprioritize TOI-1437 b. Keep the two systems in the history of the eight timing survivors. Neither passes the Track A photometric threshold. This investigation covers two targets only.

## Excess scatter survives, periodicity is fragile

The confirmed-primary archive reproduces the quoted photometric results. Weighted linear ephemerides and constant durations reproduce its calibrated tail probabilities. The last two columns repeat these tests after removing the largest timing discrepancy and refitting.

| Target | Good events | Photometric ln B | Timing p | Duration p | Removed epoch | Timing p after | Duration p after |
|---|---:|---:|---:|---:|---:|---:|---:|
| HD 56414 b | 25 | 1.053 | 7.65e−7 | 6.47e−9 | +26 | 0.00155 | 2.13e−7 |
| TOI-1437 b | 38 | −0.063 | 2.89e−20 | 6.11e−18 | 0 | 3.37e−6 | 9.52e−7 |

The scatter tests assume reliable Gaussian measurement errors. To test repeatability, I searched the actual sampled epochs and repeated each frequency search on 1,000 random sign flips of the paired timing and duration residuals. Smaller probabilities indicate stronger coherence. The last column gives the change in weighted chi-square (baseline minus model) on the later half, with the moon frequency, phase, amplitude and baseline learned from the earlier half. This retrospective split uses measurements derived with a common global transit shape.

| Target and sample | Joint moon scan p | Timing sinusoid p | Fixed-shape timing sinusoid p | Moon prediction gain |
|---|---:|---:|---:|---:|
| HD 56414 b | 0.010 | 0.380 | 0.538 | +11.9 |
| HD without +26 | 0.055 | 0.611 | 0.108 | −15.7 |
| TOI-1437 b | 0.730 | 0.399 | 0.758 | −146.0 |
| TOI without 0 | 0.615 | 0.703 | 0.455 | −22.0 |

The timing sinusoid represents a dominant periodic planetary perturbation with constant duration. Neither system supports this simple alternative. Other planets remain possible. These are exploratory within-target probabilities assuming independent, sign-symmetric event errors. They account for the frequency search within each test, with no survey selection correction. The HD result corresponds to nine exceedances in 1,000 trials with a plus-one correction.

## What the flux supports

I refit all 63 transits from two-minute SPOC PDCSAP data at quality zero, using an exposure-integrated BATMAN template with the archive geometry and depth fixed. I profiled local linear and quadratic baselines within two transit durations on either side. The fixed-shape timing estimates agree across baseline choices to one minute. Fixing duration can suppress genuine TDVs, so I also tested the joint predictions directly.

* **HD 56414 b** shows opposing shifts at epochs −6 and −5 of +25.8 and −27.8 minutes, paired with duration changes of −58.7 and +62.8 minutes. This leaves egress nearly fixed in both events. Holding the shape fixed gives +1 and +3 minutes with linear baselines. Epoch +26 still shifts by −65 minutes, but the improvement over zero offset is only 2.4 in the white-noise chi-square approximation. Without +26, fixed-shape timing RMS about an unweighted line falls to 8.3 minutes from 14.8 for the original fits. The [discovery paper](https://iopscience.iop.org/article/10.3847/2041-8213/ac80f4) flags a sector 1 transit and sector 4. Neither enters this sample.
* **TOI-1437 b** has a sector 52 event at epoch 0 fitted +139 minutes late and +261 minutes longer. Its inferred ingress moves only about nine minutes. Fixing shape gives +23 minutes and a gain of just 0.8. The archive's Keplerian to fitted scaled semimajor axis ratio is 1.61, so a stellar-density-constrained geometry would be a useful sensitivity check.

For each selected joint solution I shifted and stretched the template by its predicted deviations after projecting out the linear ephemeris and mean duration. I varied both deviations together from zero to full amplitude in 5% steps. Below, positive gains improve on the archive ephemeris and shape. Noise uses the median absolute cadence difference divided by 0.954. These scores ignore correlated flux errors and reuse the discovery data.

| Template | Full gain, linear | Full gain, quadratic | Best scale, linear | Best gain, linear |
|---|---:|---:|---:|---:|
| HD peak | −42.9 | −43.8 | 20% | +4.6 |
| HD alternative within mass budget | −53.1 | −53.9 | 15% | +2.6 |
| TOI peak | −32.7 | −34.8 | 10% | +1.4 |

The small gains at reduced amplitude follow a search on the same data. The fitted event summaries overstate the flux support for both wobble patterns.

## Physical interpretation and scope

The circular coplanar model uses a sinusoidal timing displacement evaluated at first and last contact. Their mean shifts the center and their difference changes duration in quadrature. I scanned from the nominal [0.4895 Hill-radius prograde boundary](https://www.cambridge.org/core/journals/publications-of-the-astronomical-society-of-australia/article/on-the-possibility-of-habitable-moons-in-the-system-of-hd-23079-results-from-orbital-stability-studies/BC25DA1AD0741B8B9465DAF7E373BF4E) to 25 satellite cycles per planetary orbit, an exploratory upper frequency cutoff. Both searches use spacing 1/(8 × epoch span). The timing-only search extends to half a cycle per epoch. Fixed-shape timings receive equal weights. The archived joint fit uses the square roots of the variance calibration factors and ignores within-event covariance in fitting.

For frequency f in cycles per epoch, separation in Hill radii is (3/f²)^(1/3). Dividing wobble amplitude by the crossing time of that separation at circular orbital speed gives the satellite fraction of total mass. I treat catalog masses as nominal system totals.

* HD peaks at 20.639 cycles per epoch (1.41 days, 0.192 Hill radii). The inferred fraction is 0.668, or 8.9 of 13.3 Earth masses. The HD mass is a mass–radius estimate, so this is conditional. The best grid point whose unconstrained fit stays below half the mass has 12.641 cycles per epoch and fraction 0.493. This near-equal pair is a stress test. Boundary optima were not profiled.
* TOI peaks at 6.311 cycles per epoch (2.99 days, 0.422 Hill radii). The fraction is 0.388, or 3.7 of the [RV total of 9.6 ± 3.9 Earth masses](https://authors.library.caltech.edu/records/dz972-xq676). Its lack of coherence makes this an illustrative fit only.

The Hill cut alone cannot establish longevity. These diagnostics omit moon occultations, eccentric or inclined orbits, tidal survival, full N-body perturber fits and joint RV modeling. No satellite mass measurement or exclusion limit follows. Before further dynamics, preserve the joint timing–duration likelihood per event and require the predicted shifts to improve unseen flux.

## Reproduction

From the repository root, run the following against the local archive in `build/validation-worktree/results_archive/tess` and the FITS files in `data/raw`. The first pass extracts timings, the scan writes templates and the final pass evaluates them.

```sh
.venv/bin/python research_notes/tess_dynamics/check.py
.venv/bin/python research_notes/tess_dynamics/scan.py
.venv/bin/python research_notes/tess_dynamics/check.py
```

[Scan results](../research_notes/tess_dynamics/scan.csv) and [event tables and scripts](../research_notes/tess_dynamics/) include both baseline fits. Flux columns use baseline degree followed by the scale index from 0 to 20. For fixed-shape scans the power and prediction gains use squared minutes.
