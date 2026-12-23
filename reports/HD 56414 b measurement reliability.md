# HD 56414 b measurement reliability

**Remove HD 56414 b from active dynamical follow-up on the current TESS evidence.** Keep it as a pipeline calibration case. Constant transits placed in the star's own light curve frequently produce comparable timing scatter, duration scatter and apparent moon periodicity. This supersedes the provisional recommendation in the [two-system investigation](TESS%20dynamical%20follow-up.md).

## How often did controls match the signal?

| Statistic | Archived observations | Median control | Fraction at least as large |
|---|---:|---:|---:|
| Timing χ² after linear ephemeris fit | 71.30 | 58.08 | 37.3% |
| Duration χ² after constant fit | 86.03 | 83.42 | 47.8% |
| Largest absolute timing residual in calibrated σ | 4.79 | 4.40 | 45.3% |
| Largest absolute duration residual in calibrated σ | 4.22 | 5.21 | 71.7% |
| Best joint moon Δχ² | 59.99 | 41.65 | 26.1% |
| Fraction of joint χ² explained by best moon | 38.1% | 29.4% | 11.5% |

Both scatter statistics simultaneously reached the archived values in 30.9% of 20,000 simulated series. The last two rows use 2,000 separately drawn series. The previous sign-flip estimate of 1% conditioned on the particular magnitudes, uncertainties and within-event pairings in the observed series. Injections let those vary with the noise and fitting process. They provide a more direct test of measurement reliability. The two percentages answer different questions.

The alternative reduction of the 25 real transits gave the same conclusion. Both scatter thresholds were reached in 28.3% of controls. The best frequency moved from 20.639 to 21.639 cycles per epoch, an integer alias. Of 2,000 controls, 412 matched the new gain and 136 matched its explained fraction.

## What went wrong with the errors?

Among 459 accepted constant injections, 33 timing estimates (7.2%) and 48 duration estimates (10.5%) missed the injected truth by more than three calibrated standard errors. The nominal one-sigma intervals covered 61.7% and 61.4% respectively. A single scale factor would miss the long tails. The central 95% of absolute errors extended to 3.40 and 4.54 quoted standard errors.

![Joint likelihood profiles](../research_notes/hd56414/profiles.png)

The plotted fits allow the depth and local baseline to change at every grid point. At epochs −6 and −5 the inferred first contact shifts by +55 and −59 minutes, while last contact shifts by −3.6 and +3.6 minutes. Motion of one edge can look like both timing and duration variation. At +26 the archive places the midpoint 41 minutes early. The joint fit costs only 5.1 in χ² to return both measurements to the nominal transit. At −6 and −5 those costs are 3.8 and 2.7.

Across 25 events the median ratios of grid-weighted width to calibrated error were 1.53 for timing and 1.82 for duration. These descriptive widths use exp(−Δχ²/2) on a uniform grid spanning ±120 and ±240 minutes, with steps of two and four minutes respectively. They depend on grid bounds and the profile approximation. The contours are illustrative, without a Gaussian coverage guarantee.

## Design and limitations

- Used the 25 archive-approved epochs, each in a distinct sector. Refit quality-zero two-minute PDCSAP data in ±0.475-day windows with local median normalization, six-sigma clipping and the archived fitter, free depth, linear baseline, global template and target noise scale. All 25 passed. Median absolute differences from archived timing and duration were 0.09 and 0.12 minutes. This replay bypasses the upstream archive detrending.
- Added identical transits on integer-day offsets up to 27 days from each event in the same sector. The disjoint windows avoid the real planet and include at least 450 valid cadences before clipping. Of 533 trials, 459 passed the archived fitter's quality criteria. Applied the archive variance calibration to both channels.
- Sampled one accepted injection per sector, preserving paired measurements and errors. Refit the weighted linear ephemeris and mean duration each time. Repeated the [same joint frequency search](../research_notes/tess_dynamics/scan.py) with the same sampled epochs and verified the archived gain to within 0.001. The empirical rates are conditional on the selected sectors and successful fits. Reusing 13–24 controls per sector limits precision. These are neither independent survey realizations nor probabilities that a moon exists.
- This test does not distinguish stellar variability from instrument noise or rule out weaker dynamics. It does show why small analytic scatter probabilities alone are unreliable here. For similar targets, test the full search on target-specific injections, retain joint likelihoods and require predictive improvement on independent flux before promotion. No production thresholds or candidate tables were changed.

## Reproduction

Run from the repository root with the archived validation worktree and local FITS files present.

```sh
.venv/bin/python research_notes/hd56414/audit_events.py
.venv/bin/python research_notes/hd56414/profiles.py
.venv/bin/python research_notes/hd56414/peak.py
MPLBACKEND=Agg .venv/bin/python research_notes/hd56414/plot.py
```

The peak script runs the scatter controls first. [Fits](../research_notes/hd56414/fits.csv) use offset zero for observations. [Peak results](../research_notes/hd56414/peaks.csv) begin with the archive and replay, followed by 2,000 controls. See also [profile summaries](../research_notes/hd56414/profiles.csv) and [scatter comparisons](../research_notes/hd56414/comparison.csv).
