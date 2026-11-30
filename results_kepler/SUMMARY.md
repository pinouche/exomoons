# Exomoon search in Kepler data (quarters 0-17, 2009-2013)

> **Superseded by the final run, `results_kepler2/SUMMARY.md` (30 Nov 2026).** This first run is kept as a record.
> Two statements below were wrong, both because of pipeline bugs fixed in the final run: Kepler-318 c's transits
> are not "too shallow to time" (the per-transit fits required 20 points, which dropped every Kepler transit
> shorter than ~3.3 h; 69 of its 89 transits are timed in the final run), and its signal "stronger than all 100
> fakes" came from the first-pass cadence rejection cutting hours of data beside its transits, which the fakes
> did not get (see `results_kepler/k318c/`). In the final run Kepler-318 c is rejected.

## Result

**No credible exomoon.** The closest call is Kepler-318 c. All 2,768 Kepler planets and candidates with orbits of 10 days or more (plus the
benchmark systems) were searched with the same four tests as the TESS runs. 522 triggered at least one. Every
Pandora signal then went through every rerun, whatever its quick-check flags said. 6 signals pass every rejecting
test, and 2 of them also show evidence outside the planet's transit. Neither of the 2 survives the per-star
false-alarm test or a look at what the moon model fits: both stars vary strongly, and their own noise
produces moon signals of the same kind at random times.

## Data

- **Planets:** the NASA Exoplanet Archive's cumulative KOI table (CONFIRMED and CANDIDATE: 4,725) plus 4 confirmed
  Kepler planets that are not KOIs (Kepler-1708 b, Kepler-1654 b, KIC 3558849 b, Kepler-150 f). Kepler-1708 b's
  epoch is missing from the archive; it was measured from its two transits (BKJD 772.2 and 1509.3).
- **Searched sample:** every planet with P >= 10 d (moons of closer planets rarely survive), plus Kipping et al.
  (2022)'s cool-giant cuts (0.5-2 Jupiter radii and insolation < 1 Earth's, Teq < 300 K or P > 400 d) and the
  benchmarks: 2,768 planets on 2,317 stars.
- **Light curves:** 36,946 long-cadence (29.4-min) PDCSAP files, 16 GB, from MAST.

## What was searched

| Step | Planets |
|---|---|
| Searched | 2,768 |
| Fully analysed (transits found, SNR >= 7) | 2,515 |
| Moon tests run (room for a long-lived moon) | 2,504 |
| Timing and duration tests (>= 4 well-measured transits) | 880 |
| Stacking test | 1,100 |
| Signal in at least one test | 522 (Pandora 467, TTV 94, TDV 51, stacking 15) |
| Pass every rejecting test | 6 |
| ... and show moon evidence outside the planet's transit | 2 |
| **Credible after the false-alarm test and review** | **0** |

Not analysed: 148 with too low SNR, 93 whose transit fit failed, 6 with fewer than 2 transits, 6 whose fitted
duration disagrees with the catalog. Timing errors were calibrated on 412 single-planet systems: errors x1.59
(times) and x1.39 (durations).

## The screening

All of the TESS tests are kept, and four were added for Kepler:

| Test | From | What it does |
|---|---|---|
| Quick checks | TESS runs | centroids and background in the moon zone, momentum dumps, physical limits on TTVs, TDVs and stacked dips, known companions, crowding |
| Depths no moon explains | TESS full archive | transits missing or too shallow at covered epochs, depth steps between quarters |
| Drop 1 / drop 2 | TESS runs | Pandora refitted without the one or two transits that carry most of the signal |
| Detrending windows, seeds | TESS runs | Pandora rerun with windows of 3 and 6 transit durations and two other seeds |
| Aligned test | TESS full archive | massless moon after moving every transit onto a constant period (removes timing and duration changes) |
| Cosine and SAP detrending | Kipping et al. 2022 | a robust cosine filter, and the raw simple-aperture flux instead of PDC |
| Simultaneous GP | Pandora review | Pandora's own GP noise model fitted with the transit, on the light curve not detrended first |
| Outside the transit | TESS shortlist | the aligned test on the data beside the planet's transit only (second tier: ranks, does not reject) |
| Planet-only false alarms | Heller & Hippke 2024 | the planet's own transit, without a moon, placed at other times of the real light curve |

Every Pandora signal got every rerun until one rejected it (TESS runs skipped the reruns for signals already
rejected by quick-check flags). Of the 467 Pandora signals, the aligned test rejected 165; the simultaneous GP
rejected 27 of the 99 that reached it.

## Benchmarks

| System | Literature | This search |
|---|---|---|
| Kepler-1625 b | moon claim from Kepler + Hubble (Teachey & Kipping 2018); disputed (Kreidberg et al. 2019, Heller & Hippke 2024) | Kepler data alone: ln B -0.1, no signal |
| Kepler-1708 b | 2 ln B = 4.95 (Kipping et al. 2022); -4.0 to 2.8 depending on detrending (Heller & Hippke 2024) | ln B -0.5, no signal; one transit carries almost all of the fit improvement |
| Kepler-1513 b | exomoon-corridor TTVs (Kipping & Yahalomi 2022); a perturbing planet (Yahalomi et al. 2024) | ln B 260 from its TTVs; does not pass Pandora's own jackknife; flagged as a known TTV planet |
| Kepler-150 f | moon-like signal rejected for starspots (Kipping et al. 2022) | ln B 4.1, rests on one of its two transits |
| KOI-3761.01 | rejected as an eclipsing binary (Kipping et al. 2022) | rejected (fit at a prior edge, crowded aperture) |
| KOI-868.01 | listed as an unconfirmed moon candidate | ln B 1,812 from timing variations; after aligning, the moon rests on one transit |

## Sensitivity (injection-recovery)

332 runs on 8 quiet cool giants (one no-moon control each; the controls stay quiet). Recovery by Pandora before
vetting:

| Moon radius (Earth radii) | 1 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|
| Recovered, Kepler cool giants | 43% | 68% | 96% | 97% | 92% |
| Recovered by any test, TESS full archive | 12% | 23% | 37% | 40% | 55% |

Of the 252 recovered moons, the aligned test keeps 77 % and the outside-the-transit test 57 % (most moons of
3 Earth radii or more beyond 0.1 Hill radii; few 1 Earth radius moons, which are found through the planet's
wobble rather than their own transits). The simultaneous-GP rerun keeps 26 of 30 (all of 2-6 Earth radii).

## The six signals that pass every rejecting test

| Signal | P (d) | R (R_earth) | Kp | ln B | aligned | outside transit | GP | false moons from the planet alone | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| Kepler-318 c (KOI-1779.02) | 11.8 | 3.5 | 13.3 | 398 | 537 | 534 | 4.2; 2.9 (two-term GP) | 99 of 100 (median 118) | gone when the star's variability is modelled; see below |
| KOI-2691.01 | 97.4 | 3.1 | 15.0 | 91 | 87 | 84 | 170; 168; 171 | 25 of 40 (median 27) | star varies by ~1 %; real signal at the 95-98th percentile of the fakes |
| Kepler-636 b (KOI-652.01) | 16.1 | 4.4 | 13.7 | 9.0 | 13.8 | 0.6 | 4.2 | 15 of 30 | consistent with noise |
| KOI-2613.01 | 51.6 | 2.4 | 16.0 | 7.8 | 14.2 | -0.6 | 8.0 | 1 of 30 | weak, inside the transit only |
| KOI-3072.01 | 24.3 | 2.0 | 15.6 | 7.4 | 13.7 | -2.2 | 3.4 | 1 of 30 | weak, inside the transit only |
| KOI-8089.01 | 141 | 41.5 | 12.8 | (TTV only) | | | | | 41.5 Earth radii: a star, not a planet |

- **KOI-2691.01** (Kp 15.0 K dwarf, 1 % variability): after aligning its transits (which vary by -57 to +81 min),
  the massless moon fits broad 900-ppm dips 5-13 h from 4 of the 14 transits, where the light curve wiggles by
  +-1,000 ppm on hour time scales. The planet's own transit, without a moon, placed at 40 other times of this light
  curve gave a moon in 25 cases, 24 of them with evidence outside the transit; 2 of 40 were stronger than the real
  signal. GP noise models do not remove it (one SHO term 170, two terms 168, rotation + SHO 171): a noise model
  fitted away from the transits does not capture the hour-scale wiggles, but the false-alarm test shows that this
  star's light curve makes such signals on its own.
- **Kepler-318 c** (G star, ~0.9 % variability on ~1-day time scales; its transits are too shallow to time one by
  one, 3 of 89): the moon model fits a broad 350-ppm, 5-h dip over and beside the transit in a few noisy epochs.
  Placed at 100 other times, the planet alone gave a moon 99 times (median ln B 118, up to 372), all of them passing
  the aligned and outside-the-transit tests. The real signal is stronger than all 100, so it is not only this star's
  noise at a random time; but when the variability is modelled together with the transit instead of detrended first,
  it falls from 398 to 4.2 (one GP term) and 2.9 (two terms, below the threshold of 3). Its single transits cannot be
  timed, and its period is close to 5:2 times that of Kepler-318 b, so unresolved timing variations cannot be ruled
  out either; 15 % of the fit improvement comes from the 8 epochs in which b transits inside c's window. It is the
  closest call of the search, not a candidate.
- **KOI-2613.01 and KOI-3072.01** are not produced by noise at other times (1 false moon in 30), but their
  evidence lies inside the planet's transit only (no moon transit beside it), around stars of Kp 15.6-16.0 and
  planets of 2.0-2.4 Earth radii: a detectable moon would have to be nearly as large as the planet.

## A miscalibrated check that was dropped

Kepler-318 c's single transits cannot be timed, so its transits were also timed in stacks per quarter. Its
quarter stacks scattered with p = 0.001, which first looked like timing variations. The same check on 108 control
planets without any signal flagged 73 % of them (median chi^2 per degree of freedom 4.3, a heavy tail even after
rescaling): it cannot tell timing variations from noise in shallow stacks. It is recorded as a diagnostic
(`stack_ttv_*`) and rejects nothing.

## Caveats

- **Targeted search:** known KOIs and confirmed planets only; long-cadence data only (no 1-min data).
- **Two-transit planets** (many cool giants) can be searched but never pass: the refits without the strongest
  transit need three or more. Kepler-1708 b-i could not have passed this screening whatever its ln B.
- **The outside-the-transit test ranks, it does not reject:** it keeps 57 % of recovered injected moons.
- **The false-alarm test** (planet-only injections) was run on the 6 survivors only; it is the slowest test.
- **Injections were run before the fit-window fix** (Pandora assumes a solar-mass star for the moon zone): for two
  of the eight targets (0.76 and 0.47 solar masses) the windows were ~9 % and ~29 % too narrow, so their recovery
  of moons on wide orbits is, if anything, underestimated. The search and the screening used the fixed windows.
- **Pandora's moon-mass prior** ignores the moon's size (see `pandora_review/`); the aligned test with a massless
  moon is what guards against timing-driven fits.

## Files

- `results_kepler/search_p10.csv`: every searched planet; `search_results_ranked.csv`: with the signal selection.
- `results_kepler/candidates.csv`: the 522 signals, every rerun, the flags, `survives` and `strong`.
- `results_kepler/injections_giants.csv`, `gp_test_injections.csv`: injection-recovery and test validation.
- `results_kepler/fpr_koi2691.csv`, `fpr_survivors.csv`, `fpr_koi1779_more.csv`: planet-only false alarms.
- `results_kepler/stack_timing_controls.csv`, `vetting_stack_timing.csv`: the dropped stacked-timing check.
- `pandora_review/README.md`: the review of Pandora's code that led to the GP rerun and the window fix.
