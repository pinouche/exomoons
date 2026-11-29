# Exomoon search in the full TESS archive (sectors 1-108)

## Result

**No exomoon candidates.** I searched 6,519 known transiting planets and planet candidates across all
public TESS sectors. 2,734 of them have room for a long-lived moon and went through all four tests. 553
triggered at least one test. 14 of those passed the vetting carried over from the one-year run. None
survives two new checks and a review by eye:

- **5 are transit timing variations, not moons.** The planet's own transits arrive early or late. Pandora
  can fit that with a moon only if the moon is impossibly dense: 25 Earth masses inside 1 Earth radius
  for HD 332231 b. With every transit moved onto a constant period, no moon signal is left.
- **3 have transit depths that no moon can produce.** TOI-139 b's transit vanishes in later sectors.
  TOI-4614.01's depth drops by a third between sectors. TOI-4505.01 is a strongly
  pulsating star.
- **2 rest on a single transit:** HD 207897 b and TOI-4298.01.
- **2 orbit stellar binaries**, according to TFOP spectroscopy: TOI-1874.01 and TOI-1985.01. These
  are not planets.
- **2 are timing-only signals that the planet+moon model does not explain:** TOI-1751 b and
  TOI-5171.01.

With six years of data, each planet has many more transits than in the one-year run (`results/`).
Injected moons of 3-4 Earth radii are now found ~40% of the time (one-year run: ~9%), 2 Earth radii
moons one time in four, and the best targets reach 1-2 Earth radii.

**Not moons, but worth a look:**

- **TOI-1859 b** (P = 63.5 d): a smooth ±10-minute timing oscillation over six years, from 14 transits.
  This points to an unseen companion.
- **HD 332231 b** (TOI-1456.01, P = 18.7 d): transits up to 24 minutes early (χ² = 1,329 for 7
  transits; consecutive transits agree). ExoFOP already notes "possible TTVs".
- **TOI-139 b** (P = 11.07 d): the transit is clear in sectors 1 and 28 (~950 ppm). In sector 95 it is
  absent at its predicted times (16 ± 84 and 115 ± 90 ppm), and in sector 106 it is at most half as
  deep. The catalog ephemeris puts those transits within ~10 minutes of where I looked, and all five
  sectors are SPOC 2-min data of the same star. See `figures/TOI-139.01_transit_windows.png`.

## Data

- **Window:** TESS sectors 1-108 (July 2018 to about August 2026).
- **Targets:** 9,956 planets on 8,659 stars: ExoFOP TOIs without false positives, plus NASA Exoplanet
  Archive confirmed transiting planets. 9,727 of them, on 8,473 stars, have data.
- **Light curves:** 65,690 files (91.8 GB). 42,092 are SPOC 2-min light curves. 7,882 are TESS-SPOC and
  15,716 QLP full-frame-image light curves, for stars and sectors without 2-min data.
- **One depth across products:** the products correct differently for light from neighbouring stars.
  For 803 stars (821 planets), I rescaled each product to the SPOC 2-min depth before the moon tests
  (`dilution.py`). Without this, such stars gave a Pandora hit 55% of the time, against 9% for the rest.

## What was searched

| Step | Planets |
|---|---|
| Data in sectors 1-108 | 9,727 |
| Fully searched (at least 3 transits with data, transit SNR at least 7) | 6,519 |
| Moon tests skipped: no room for a long-lived moon (Hill-stable zone within ~1.5 Roche radii) | 3,785 |
| Pandora planet+moon vs planet-only test | 2,734 |
| Timing and duration tests (at least 3 well-measured transits) | 1,923 |
| Stacking test | 2,626 |
| Signal in at least one test | 553 |
| Passed the vetting of the one-year run | 14 |
| Passed the two new checks | 4 |
| **Survived the review by eye** | **0** |

Not searched: 2,895 with too low SNR, 158 with fewer than 3 transits, 124 whose transits fell in data
gaps, 27 whose fitted duration disagrees with the catalog, 3 duplicates, and 1 with no usable data.

The tests are the same as in the one-year run: the Pandora 2.1 `detect` Bayes factor (ln B > 3 with
its jackknife passed), transit timing (TTV), transit duration (TDV), and stacking around the transits
(orbital sampling effect). Timing errors were calibrated on 1,260 single-planet systems. That inflated
the errors by 28% for times and 24% for durations (χ² scaled by 1.65 and 1.54), against ~10% in the
one-year run.

## Why the 553 signals are not moons

A signal can fail more than one check.

| Test | Signals | Main reasons |
|---|---|---|
| Pandora | 295 | 141 already failed the quick checks, so Pandora was not rerun for them. Of the 154 rerun, 104 vanish without their two strongest transits. 69: fit pinned at a prior edge. 51: some transits missing or shallower than a moon allows. 45: known TTV planet or known companion planet. |
| TTV | 185 | 151: timing variations larger than any Hill-stable moon can cause (median 3 times the limit). 53: known companion planet. |
| TDV | 205 | 204: duration variations of 9-27% RMS (median 16%). A moon can cause at most 2.4% for a typical one of these planets (0.4-14% across them). |
| Stacking | 53 | 51: the dip sits at the transit edges and disappears when the hidden zone is widened by the timing scatter. 44: deeper than a moon smaller than the planet could make. |

Known timing-variation planets show the mechanism behind the new checks: TOI-199 b (ln B = 964),
TOI-1130 c (568) and TOI-216 (452) all give huge Pandora Bayes factors. The vetting rejects them through
the catalogs, but a timing variation nobody has catalogued yet would pass. That is what happened with
HD 332231 b and TOI-1859 b.

## The 14 signals that passed the first round

| Planet | P (d) | Radius (R⊕) | Signal | Why it is not a moon |
|---|---|---|---|---|
| HD 332231 b (TOI-1456.01) | 18.7 | 9.1 | Pandora ln B 987, TTV | Transits 24 min early to 10 min late. The moon fit needs 25 M⊕ inside 1 R⊕. Aligned: ln B -0.6 |
| TOI-1859 b | 63.5 | 9.8 | Pandora 173, TTV | Smooth ±10 min timing oscillation over 6 years. Aligned: 1.6 |
| TOI-131.01 | 6.2 | 16.1 | Pandora 114, TTV | V-shaped, grazing; ExoFOP: "previously retired as BEB". Aligned: 1.3 |
| TOI-1412.01 | 4.7 | 7.0 | Pandora 32, TTV | Grazing (b = 1.0), 22-min transit. Aligned: 0.3 |
| TOI-4409 b | 92.5 | 7.4 | Pandora 20, TTV | Largest timing offsets in the 30-min full-frame transits. Aligned: -1.8 |
| TOI-139 b | 11.1 | 2.5 | Pandora 18 | Transit missing in sectors 95 and 106 (6.9σ shortfall) |
| TOI-4614.01 | 13.8 | 10.4 | Pandora 60 | Depth ~9,100 ppm in sectors 42-43, ~6,000 ppm in sectors 70-71 (9.3σ step). ExoFOP: V-shaped, possible eclipsing binary |
| TOI-4505.01 | 19.5 | 17.3 | Pandora 11 | ExoFOP: strong stellar pulsations. Red-noise factor 5.8; some transits too shallow (7.0σ) |
| HD 207897 b (TOI-1611.01) | 16.2 | 2.3 | Pandora 25 | Aligned: ln B 4.5; without its strongest transit: -1.2 |
| TOI-4298.01 | 722 | 2.7 | Pandora 45 | Two transits. Aligned: 22; without the stronger one: -0.5 |
| TOI-1874.01 | 17.9 | 19.2 | Pandora 60 | Passes every automated check (aligned 57; 51 without the strongest transit). TFOP: single-lined spectroscopic binary. A 1.7 Jupiter-radius companion is a star. Its transit depths scatter by ~±15%, which a moon crossing the star with it can mimic |
| TOI-1985.01 | 30.8 | 23.8 | Pandora 39 | Passes every automated check (aligned 9.9; 3.2 without the strongest transit). TFOP: double-lined spectroscopic binary, V-shaped |
| TOI-1751 b | 37.5 | 3.0 | TTV | Passes every automated check. Pandora ln B 0.1. Its largest timing offsets come with its largest duration changes (Spearman ρ = 0.67), i.e. distorted transits. A moon's timing and duration changes peak a quarter of its orbit apart |
| TOI-5171.01 | 15.8 | 10.8 | TTV | Passes every automated check. 4 transits of a Tmag 13.4 star. Durations vary by -18% to +31% (a moon: at most 7% here). Pandora ln B 2.6 |

"Aligned" is the first new check below. All 14 have diagnostic figures in `figures/`.

## Two new checks

The vetting of the one-year run let 14 signals through, so I looked at them one by one. Two kinds of
false positive kept appearing, and the pipeline now tests for both (`src/exomoons/vet.py`):

1. **A moon must show its own transits.** Pandora's prior lets a moon weigh up to half the planet
   whatever its size. Timing or shape changes of the planet's own transit can then earn a large Bayes
   factor with a small, impossibly dense moon.
   - A massless moon alone does not fix this. A large moon dip next to ingress fills part of a timing
     shift: for HD 332231 b, ln B only drops from 987 to 771.
   - So the test first moves every transit onto the constant-period ephemeris: it shifts each transit
     by its O-C and scales the in-transit part to the average duration. Then it asks Pandora again
     with a massless moon, with and without the strongest transit.
   - On 12 injected moons that the search had recovered (2-6 R⊕), the test kept 9. The three it lost
     (2, 3 and 4 R⊕) were found mainly through the planet's wobble: with their transits aligned, ln B
     is 4.7 or less.
2. **Depths no moon explains.** A moon can deepen a transit by at most ~49% (its radius is at most 0.7
   planet radii in Pandora's prior), but cannot remove it. Its extra depth changes from transit to
   transit, not from sector to sector. The pipeline flags two patterns at more than 5σ:
   - some well-covered transit is shallower than the deeper half of the transits divided by 1.49.
     This now includes epochs that the per-transit fits had dropped for lacking a 5σ depth.
   - the depth steps between sectors while the transits within each sector agree.
   These depth flags apply to 86 of the 553 signals.

These checks were designed after seeing the 14 survivors. Both rest on what a moon can and cannot do,
and both were applied to every signal (the aligned test to every Pandora signal still standing). Without
them, 10 of the 14 would have been reported as candidates. The remaining 4 failed only on catalog
information or on the timing pattern, which the review checked by eye.

## Sensitivity (injection-recovery)

378 runs on 12 priority planets (at least 4 Earth radii, P at least 10 days, Tmag at most 12): one
no-moon control per planet and 366 injected moons. Each moon comes from Pandora's planet+moon model and
is multiplied into the real light curve; then the whole pipeline runs unchanged. Stars whose products
were rescaled to one depth are not used, because the rescaling would also scale the injected moon.

A test counts as recovering a moon on a planet only if it stays silent on that planet's no-moon
control. For Pandora, silent now means ln B < 3. Under the old rule, a control that only failed the
jackknife still counted as silent. TOI-6454.01 (control ln B = 11.4) then "recovered" every 1 Earth
radius moon. Pandora is therefore scored on 8 of the 12 targets. Both runs below are scored the same
way.

| Moon radius (Earth radii) | 1 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|
| Typical moon dip (ppm) | 46 | 182 | 410 | 619 | 1,098 |
| Recovered by any test, full archive | 12% | 23% | 37% | 40% | 55% |
| Recovered by any test, one-year run | 0% | 3% | 9% | 9% | 44% |
| Recovered by Pandora, full archive (8 targets) | 12% | 26% | 42% | 45% | 80% |

Recovery is measured at the detection stage, before vetting. It depends strongly on the target:

| Target | Tmag | Radius (R⊕) | Transits | What it recovers |
|---|---|---|---|---|
| TOI-1710 b | 8.9 | 5.1 | 8 | 83% of 1 R⊕ moons, all 2-3 R⊕ moons |
| TOI-481 b | 9.4 | 11.1 | 53 | 83% of 3 R⊕ moons, all 4-6 R⊕ moons |
| TOI-2264.01 | 10.6 | 4.2 | 5 | 78% of 2 R⊕ moons, 89% of 3 R⊕ moons |
| TOI-5233.01 | 11.2 | 5.8 | 29 | Half of 1-2 R⊕ moons, 83% of 3 R⊕ moons |

For scale: the disputed Kepler candidates are Kepler-1625 b-i (~4 Earth radii) and Kepler-1708 b-i
(~2.6 Earth radii). The full TESS archive would catch such moons around its best targets. Around a
typical target it would not.

## Caveats

- **Targeted search.** Only known planets and TOIs were searched; there was no blind search.
- **Post hoc checks.** The two new checks were added after looking at the survivors (see above). The
  final four were rejected by eye, on TFOP spectroscopic classifications and on the timing pattern.
- **Catalog ephemerides.** Planets whose catalog ephemeris misses their transits are lost. Large TTV
  systems such as TOI-1130 b and TOI-216 fall into this group, as in the one-year run.
- **Injections, before vetting.** The recovery fractions do not include the vetting. On 12 recovered
  injected moons, the new aligned test kept 9 (see above). Stars with rescaled products were not
  injected.
- **Pipeline versions.** Stars searched before `dilution.py` existed were checked afterwards. Stars
  with consistent products give identical results with or without it. The 534 stars it changed were
  searched again (wave 8).
- **No full Pandora fits or pixel-level check.** No signal survived the review, so the slower
  nested-sampling fits and the target-pixel check were not needed (`vet.full_fit`, `tpf.py`).

## Files

- `results_all/search_results_ranked.csv`: every planet with every test statistic and signal flag.
- `results_all/candidates.csv`: the 553 planets with signals, their vetting results, and why each was
  rejected (`flags`).
- `results_all/vetting_raw.csv`: raw vetting output, including the new checks (`dlnz_aligned`,
  `dlnz_aligned_drop1`, `depth_missing_sigma`, `depth_step_sigma`).
- `results_all/injections_scored.csv`: injection-recovery results.
  `results_all/aligned_test_injections*.csv`: the aligned test on recovered injected moons.
- `results_all/figures/`: sample, null distributions, injection-recovery, a diagnostic figure for each
  of the 14 signals (plus TOI-352.01 and TOI-199 b), and TOI-139 b's transit windows.
- `results_all/search/<planet>/`: per-planet fit summary, per-transit fits, and stacked profile.
- `README.md`: how to rerun the pipeline (`EXOMOONS_RUN=all uv run exomoons <stage>`).
