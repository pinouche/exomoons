# TOI-1174 b forecast uncertainty

**The January 15 and February 11 forecasts do not reliably separate a moon from a linear ephemeris.** The original 18-minute advances are point estimates. Even if the satellite period lies near 40.33 hours, both dates allow a transit later than the frozen linear forecast. Keep the existing [locked predictions](../research_notes/TOI-1174_prediction/locked_predictions.csv) for prospective scoring.

![January midpoint uncertainty](../research_notes/TOI-1174_prediction/january.png)

## Primary model

All offsets below are minutes relative to the original linear point forecast. The central 95% intervals describe true midpoints under the local 25% mass-cap model, before measurement noise. A negative offset means early.

| Date in 2027 | Frozen offset | Median | 95% interval | Chance at least 10 min early |
|---|---:|---:|---:|---:|
| Jan 15 | −18.2 | −7.3 | −29.0 to +16.7 | 41% |
| Feb 11 | −18.4 | −7.5 | −29.6 to +17.0 | 42% |
| Mar 10 | −18.4 | −7.7 | −30.0 to +17.3 | 43% |
| Apr 5 | −18.2 | −7.8 | −30.5 to +17.5 | 43% |

Conditioning on the selected peak gives a median satellite period of 40.3325 h and a 95% range of 40.3186–40.3490 h. Small period differences accumulate over many cycles. The frozen fit is at the mass ceiling. Averaging over smaller amplitudes, phases and possible period corrections moves the forecast toward the linear prediction.

On January 15, integrating over the full orbital search gives −0.3 min (−22.5 to +21.6). The linear model alone gives +0.1 min (−20.9 to +20.9). Using the alternative extraction for the local moon model gives +0.5 min (−18.6 to +18.9). The timing-only sinusoid is also broad (−37.0 to +25.2). The intervals overlap substantially. These results do not assign probabilities to the existence of a satellite.

## Observing strategy

Two nearby transits at different phases can suppress common uncertainty in the planet's ephemeris. Compare the observed separation with the separation in the locked linear forecast. Assuming independent two-minute Gaussian timing errors for each visit and no additional astrophysical timing jitter, the local 25% model gives the following differences.

| Dates | Median difference | 95% interval |
|---|---:|---:|
| Jan 15 and Feb 11 | −0.2 min | −5.9 to +5.5 min |
| Jan 15 and Jan 24 | +6.3 min | −16.2 to +20.2 min |
| Feb 11 and Feb 20 | +6.2 min | −16.1 to +20.1 min |

The linear range is about ±5.6 minutes for each pair. The two originally prioritized visits are three planetary periods apart, corresponding to almost 16 satellite revolutions. They repeat almost the same phase. If time is available, prefer consecutive transits and seek a third event to test repeatability. A timing difference alone cannot identify the cause. The alternative extraction gives a January 15–24 median of −1.3 min. These are exploratory timing comparisons, with no visibility or weather assessment.

## Method and checks

- Used the [18 original fits](TOI-1174%20b%20prediction%20tests.md) and their calibrated timing and duration uncertainties. The existing capped circular model gives the mean and difference of two contact shifts. Fit the planet intercept, period correction and constant duration jointly. The timing-only alternative uses a sinusoid with frequency uniform from one cycle per data span to half a cycle per epoch and amplitude uniform from 0 to 60 minutes.
- Used uniform phase and uniform satellite mass fraction from zero to the specified cap. For the local model, frequency is uniform within half an inverse data span on either side of the frozen frequency. This conditions on a peak selected using the full data. The global model uses a log-uniform frequency across the original Roche and Hill limited scan up to 25 cycles per epoch. The fixed case holds cycles per orbit constant. Catalog masses and geometry are held fixed.
- Marginalized flat linear parameters and a common log-uniform error scale. A sample with profiled chi-square Q receives weight proportional to Q raised to −(2n−3)/2. Draw the scale and correlated baseline coefficients from their conditional distributions. The local 25% median uncertainty multiplier is 2.34. This treats excess scatter as noise in the original estimates. It does not explicitly model correlated stellar noise, multimodal event errors or a new perturbing planet. The extracted timing and duration errors enter diagonally. A second fit using the local replay checks extraction sensitivity.
- Used 262,144 scrambled Sobol points per nonlinear forecast and 30,000 posterior draws. A doubled integration with a different seed moved the primary local and global January–December midpoint medians and 95% endpoints by less than one minute. This checks numerical stability only.
- Starting with six events and adding one at a time, fit 12 next-event predictions with no selected-period prior. For both the global moon model and linear ephemeris, 8/12 measured midpoints landed in the 68% interval and 11/12 in the 95% interval. Mean absolute errors were both 14.9 minutes. These intervals include the test transit's estimated measurement uncertainty with fitted noise scaling. The small retrospective sample shares survey preprocessing, and cannot validate the selected 40.33-hour peak independently.

## Reproduction

Run from the repository root with the archived inputs present. The freeze script verifies the existing forecast.

```sh
.venv/bin/python research_notes/TOI-1174_prediction/freeze.py
.venv/bin/python research_notes/TOI-1174_prediction/uncertainty.py
.venv/bin/python research_notes/TOI-1174_prediction/contrast.py
MPLBACKEND=Agg .venv/bin/python research_notes/TOI-1174_prediction/plot_uncertainty.py
```

[Transit intervals](../research_notes/TOI-1174_prediction/intervals.csv) · [Parameter intervals](../research_notes/TOI-1174_prediction/parameter_intervals.csv) · [Two-visit contrasts](../research_notes/TOI-1174_prediction/contrasts.csv) · [Backtest](../research_notes/TOI-1174_prediction/backtest.csv)
