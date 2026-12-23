# Initial measurements on 18 December 2026

These are partial, exploratory results on the repaired baseline. The prospective set has not been scored. [Protocol and restart instructions](README.md) describe scope and assumptions.

## Conditional multi-instrument reanalysis

The timing pipeline produced 1,192 target rows and 1,774 comparable leave-one-instrument-out probabilities. At p < 0.01, 110 historical flags cleared and 102 new flags appeared. These are correlated comparisons. The changes do not count independent planets. The [mass comparison](../../validation_387a0b8/multi/comparison.csv) has 224 instrument signals. Among 24 historical exclusions the following results apply conditional on the earlier fitted parameters.

| New status | Count | Targets |
|---|---:|---|
| Still excluded | 7 | TOI-1283.01, TOI-1456.01, TOI-2064.01, TOI-2548.01, TOI-7512.01, TOI-1130.01, TOI-7858.01 |
| Untestable | 3 | TOI-2425.01, TOI-402.02, K2-198 b |
| Exclusion clears | 14 | TOI-2461.01, TOI-5095.01, TOI-1935.01, TOI-7487.01, TOI-270.02, TOI-5555.01, TOI-5631.01, TOI-7491.01, HD 110067 c, TOI-514.01, TOI-172.01, TOI-270.01, TOI-5097.01, TOI-1144.01 |

Of the remaining 200 signals, 144 lack a usable bound and 56 have a bound that does not exclude the fitted mass. No new exclusions. Clearing a mass upper limit supplies no positive evidence for a satellite.

## Early target results

* TOI-139.01 has first-look ln B 44.96, depth discrepancy 3.73 and aligned_s ln B 19.58. Both exploratory screens reject on the free-depth comparison. Its five ln B values were 1.23, 1.86, 2.34, 8.63 and 10.47. The median misses the threshold of 3. Replicate with tighter convergence and inspect multimodality before relying on this veto.
* KOI-3444.01 has first-look ln B 20.49 and depth discrepancy 1.19. The shrunk alignment lacks good timing measurements. Treat the alignment as untestable.
* TOI-1267.01, a prior timing survivor, returned no detection channel under the inherited scales. Recheck after recalibration.

## Independent synthetic first looks

| Fixture | ln B | Legacy candidate vote |
|---|---:|---|
| White noise | −2.39 | No |
| Correlated noise | −0.32 | No |
| Spot anomaly and modulation | 49.09 | Yes |
| Planet-only timing variations | 1498.64 | Yes |
| Alternating dilution | 484.78 | Yes |
| Alternating duration | 273.84 | Yes |
| Small moon | −0.39 | No |
| Nominal moon | 39.89 | Yes |
| Locked moon | 17.60 | Yes |
| Nearly locked moon | 15.81 | Yes |
| Nominal moon with one precise epoch | −0.09 | No |
| Grazing planet | −0.96 | No |
| Long cadence | 1.95 | No |
| Offset initial epoch | −2.01 | No |

The sparse case returned few_transits. The strictly noiseless case produced zero scatter and failed with a nonpositive error in Pandora after divide-by-zero warnings in transit.py and search.py. Keep this explicit as an unavailable likelihood. Before changing the baseline, test a guard that returns an explicit reason prior to any inverse-variance operation. Arbitrary error floors can manufacture extremely large evidence.

Both alignment variants removed the timing-only signal, with ln B −0.27 for aligned_s and 0.28 for aligned. The first-look table cannot by itself establish either final false positives or recovery. The injected flux integrator's planet-only comparison to batman on 3,001 instantaneous samples had RMS difference 10.73 ppm and maximum 49.43 ppm. This is small relative to 450 ppm white noise but relevant for the small moon. Check convergence before inferring sensitivity.

The first development pilot moon lay inside all three reported radius, mass and period bounds. That is a plumbing check only. Campaign data remain under [the output directory](../../validation_387a0b8).

## First disagreement and negative controls

KOI-351.01 (Kepler-90 h) passes exploratory v2 with a momentum-dump caution and fails v1. The [screen record](../../validation_387a0b8/kepler/exploratory/KOI-351.01/done.json) gives first-look ln B 592.31, aligned_s 7.73, aligned 11.05, aligned after dropping the top epoch 1.87 and unaligned drop-one −4.77. At the full-data fitted parameters the remaining epochs still contribute Δχ² 487.07 against expectation 495.04. A fixed-parameter contrast against a common linear ephemeris and a refit on the remaining epochs answer very different questions here.

The three good midpoints at epochs −2, −1 and 2 give residuals −34.70, +28.44 and −7.53 minutes after a weighted linear fit. Reproduce with the [transit table](../../validation_387a0b8/kepler/search/KOI-351.01/transits.csv) using numpy.polyfit with degree one and weights 1/Tc_err, then multiply the observed minus fitted times by 1,440. Removing one epoch leaves two independent times for two ephemeris parameters and no residual timing degrees of freedom. The search catalog contains seven planets on this star. A planet-only dynamical or free-timing comparison, inspection of the dump near epoch −1 and independent transit predictions are needed before interpreting the signal. Neither the rejection nor the v2 pass establishes ground truth.

TOI-2548.01 had no legacy signal and failed the exploratory v2 GP comparison. In the synthetic spot fixture aligned_s and aligned returned ln B 47.55 and 37.07. With alternating dilution the values were 486.62 and 500.18. Neither alignment criterion alone removes these two false signals. Further vetoes can still reject them.

The development pilot on TOI-4584.01 returned all three records. The moon, constant-depth control and transit-matched control gave ln B 0.90, 0.83 and −1.13, respectively. All yielded no signal. This exercised the non-triggering path. The full prospective trigger path has yet to run.
