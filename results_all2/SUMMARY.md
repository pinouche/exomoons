# Exomoon search in the full TESS archive — final run (sectors 1-108)

This is the final TESS run (`EXOMOONS_RUN=all2`). It replaces the first full-archive run (`results_all/`, kept as
a record) and brings TESS to the standard of the final Kepler run (`results_kepler2/`): the same two bug fixes,
the same screening rules (revised on injected moons, before the real survivors were looked at), every rerun on
every signal, fair planet-only fakes, and an end-to-end measurement of the sensitivity. Every change since the
first run is listed under "What changed".

## Result

**No credible exomoon.** 6,515 TESS planets and candidates were fully analysed; 2,729 have room for a moon and
went through all four tests. 558 triggered at least one test; 16 pass every rejecting test of the final
screening, and none of them shows moon evidence beside the planet's transit. A test added after the review,
Pandora with a free transit depth per sector ("A free transit depth per sector"), removes 5 of them: 11 are left,
7 Pandora signals and 4 timing-only signals. Looked at one by one, none of the 16 is a moon:

- **8 come from transits whose depth or shape differs between sectors or data products**, on crowded stars or
  across data products. TOI-3410.01, TOI-4977.01, TOI-3586.01, TOI-4260.01 and TOI-5816.01 lose their signal once
  each sector's depth may differ; TOI-4943.01 keeps ln B 3.7 of 39 and TOI-5414.01 16 of 54. Planet-only fakes
  given each sector's real depth make false moons as strong as TOI-4943.01, TOI-4977.01, TOI-3586.01 and
  TOI-162.01, where constant-depth fakes made none. A moon deepens transits at random; it does not make all
  transits of one sector shallower.
- **TOI-4492 b is its star's noise**: all 20 of its planet-only fakes give a false moon, 15 of them stronger.
- **TOI-131.01** is a grazing transit with a slow timing drift (ExoFOP: once retired as a blended eclipsing
  binary); **TOI-1985.01** is a double-lined spectroscopic binary (TFOP).
- **HD 207897 b (TOI-1611.01)** is the least explained: weak once its transits are aligned (ln B 4.5), all of it
  inside the transit, and the full fit needs an impossibly dense moon.
- **The 4 timing-only signals** rest on a few distorted transits or on one data product (Kepler-14 b,
  TOI-2897.01, TOI-1751 b, TOI-5171.01).

A pattern found while reviewing them: most strong Pandora signals fit a moon whose period divides the planet's
almost exactly, so that the "moon" sits in the same place at every transit (see "Moons locked to the planet").

## What changed since the first run

| Change | Why | Effect |
|---|---|---|
| Per-transit fits need 8 points, not 20 | the 20-point minimum dropped short transits in 10- and 30-min full-frame data | timing tests on 1,946 planets instead of 1,923 |
| Fit windows for low-mass stars | Pandora sizes the fit windows for a 1-solar-mass star; around lighter stars the moon zone was cut (`search.prep_kw_for`) | hosts below 0.9 solar masses and planets with dropped transits searched again: 1,476 planets on 1,331 stars |
| First-pass cadence rejection keeps runs longer than 1 h | the Kepler-318 c deep-dive: whole hours of good data beside masked transits were cut on variable stars | 86 planets changed (restored cadences within reach of their fit windows), 61 searched again (24 more were already in the re-search above). Unlike Kepler, the bug did not make signals here: 11 of the 86 have one (13 %, against 20 % overall). TOI-5816.01 is a new signal from the restored data |
| Sampler retry, wide-prior refit | as in the Kepler run | |
| Rule changes (below) | decided on the Kepler end-to-end injections and planet-only fakes, before looking at the survivors | |
| Cancel-rule fix | as in the Kepler run: reruns stopped after a planet+moon prior edge | |
| Every rerun on every signal | the first run reran Pandora only on signals that passed the quick checks; signals set aside on data-quality grounds were retried later by hand (the "shortlist") | the screening order is now the same for every signal |
| Planet-only fakes get their own first pass | as in the Kepler run | |
| Free transit depth per sector (`depth` rerun, added after the review) | each sector and data product removes the light of neighbouring stars with its own aperture and contamination estimate; Pandora fitted the resulting depth steps with a moon locked to the planet. A depth factor per (sector, cadence) group now enters both models and is integrated out (`src/exomoons/depthfit.py`), with a prior measured on 303 random planets (`scripts/depth_scatter.py`) | 5 of the 12 Pandora survivors removed; none of the 10 injected moons that pass every other test lost |

The rule changes are the Kepler run's (`results_kepler2/SUMMARY.md`): the aligned test judged separately from its
refit without the strongest transit (ln B >= 2.8); only planet-only prior edges reject; channel-scoped timing and
stacking flags; centroid shifts must follow the flux; a moon-aware depth-step test; crowding (CROWDSAP < 0.9)
and a momentum dump at the strongest transit are cautions, not rejections. "Mostly full-frame-image data" stays
rejecting for TESS (the Kepler injections say nothing about it); no signal is rejected by it alone.

The free-depth test was added after the survivors had been reviewed, at the user's request, so it is post hoc:
its prior was measured on ordinary planets, not on the signals, and its cost on the end-to-end injected moons was
measured before its verdicts were used. It is the last rejecting rerun, so it acts only on what every other test
lets through. Correcting the data instead (every sector rescaled to one depth before the fit, `EXOMOONS_DIL=sector`,
`dil_sector_signals.csv`) was tried first: 39 of 45 strong locked signals stayed, and injected moons kept a median
0.47 of their ln B.

## What was searched

| Step | Planets |
|---|---|
| Data in sectors 1-108 (ExoFOP TOIs without false positives, NASA Exoplanet Archive transiting planets) | 9,727 on 8,473 stars |
| Fully analysed (at least 3 transits with data, transit SNR >= 7) | 6,515 |
| Moon tests run (room for a long-lived moon) | 2,729 |
| Timing and duration tests | 1,946 |
| Stacking test | 2,626 |
| Signal in at least one test | 558 (Pandora 297, TTV 190, TDV 207, stacking 57) |
| Pass every rejecting test of the final screening | 16 |
| ... and the free-depth test (added after the review) | 11 |
| ... and show moon evidence beside the planet's transit | 0 |
| **Credible after false alarms and review** | **0** |

Not analysed: 2,898 with too low SNR, 159 with fewer than 3 transits, 124 whose transits fell in data gaps, 27
whose fitted duration disagrees with the catalog, 3 duplicates, 1 with no usable data. Timing errors calibrated
on 1,284 single-planet systems: x1.65 (times), x1.53 (durations).

## The screening funnel

Each signal is counted at the first stage that rejects it (`figures/screening_funnel.png`):

| Stage | Left |
|---|---|
| Signals | 558 |
| Quick checks (centroid, background, physical limits, known TTV planets, full-frame data) | 186 |
| Depths no moon explains | 153 |
| Prior edges (wide-prior refit) | 108 |
| Aligned test | 45 |
| Refits without the strongest transits | 25 |
| Detrending windows, cosine filter, SAP flux, seeds | 19 |
| Simultaneous GP noise model | 16 |
| Free transit depth per sector (added after the review) | 11 |
| Moon also seen beside the planet's transit | 0 |

## Sensitivity: end to end

229 moons injected into 32 real TESS light curves (`e2e_targets.csv`: planets drawn evenly across bins of
planet radius, 2-25 R_earth, and period, 1-5 / 5-10 / 10-25 / > 25 d, among those with room for a moon; moon radii
1-6 R_earth at 0.1, 0.25 and 0.45 Hill radii), each run through the whole search, signal selection and screening
(`e2e_injections.csv`, `scripts/kepler_end_to_end.py` with the TESS period bins):

| Moon radius (Earth radii) | 1 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|
| Signal in any test | 10 % | 16 % | 18 % | 20 % | 36 % |
| Passes the screening | 0 % | 0 % | 2 % | 5 % | 24 % |
| ... and seen beside the planet | 0 % | 0 % | 0 % | 2 % | 3 % |

Overall 4.8 % of injected moons pass (11 of 229; Kepler: 12 %). TESS is limited by detection, not by the
screening: most injected moons give no signal at all, but two thirds of the 6 R_earth moons that are found pass.
Rules that reject injected moons alone: the aligned test 6, known timing-variation planets 5 (16 injections around
TOI-199 b and Kepler-396 c cannot pass), "rests on one transit", too-large duration changes and a stacking-edge
flag 1 each. "Mostly full-frame-image data", kept rejecting for TESS, rejected no injected moon. The free-depth
test, run on all 36 injected moons with a Pandora signal (`depth_rerun_e2e.csv`), loses none of the 10 that pass
every other test, so these numbers stand; injected moons keep a median 0.80 of their ln B with it (16-84 %:
0.63-1.50).

## The 16 signals that pass every rejecting test

Planet-only fakes: the planet's own transit, without a moon, placed at 20 random other times of the real light
curve (each fake with its own first-pass cadence rejection, `fpr_survivors_final.csv`); "false moons" are fakes
that Pandora calls a moon (ln B > 3, jackknife passed). Locked: the fitted moon period divides the planet's to
within 5 % of an integer (or, marked ½, of a half-integer), so the moon sits at the same place at every transit
(or alternates between two). Light from other stars: 1 - CROWDSAP.

| Signal | P (d) | R (R_earth) | Tmag | ln B | aligned | beside transit | GP | false moons from the planet alone | locked | Verdict |
|---|---|---|---|---|---|---|---|---|---|---|
| TOI-3410.01 | 3.98 | 6.9 | 11.6 | 144 | 127 | -0.1 | 31.6 | 0 of 20 (max 2.2) | 5.99 | the evidence comes from the 10-min full-frame transits of sectors 33-35, whose depths had to be scaled up x2.2 to match the 2-min data (dilution) and then scatter from 6,700 to 10,100 ppm; the 2-min sectors agree within ~500 ppm. 49 % of the light from other stars |
| TOI-131.01 | 6.24 | 16.1 | 9.9 | 110 | 6.0 | 0.1 | 100 | 1 of 20 (max 5.9) | 14.01 | the transit times drift by 14 min over six years (+4, -10, -3, +3 min in sectors 1, 28, 68, 103-104) and the fit needs a moon of 0.28 planet masses at 89 g/cm3; aligned only 6.0 is left. Grazing, V-shaped (b = 0.93); ExoFOP: once retired as a blended eclipsing binary |
| TOI-4492 b | 4.43 | 11.8 | 9.6 | 84 | 93 | 2.3 | 165 | **20 of 20, 15 stronger** (median 127) | ½ 59.5 | its star makes such signals (ExoFOP: visual binary, short-period oscillations). The best-fit moon would orbit in 1.8 h, touching the planet |
| TOI-5414.01 | 10.79 | 15.4 | 14.4 | 54 | 16.6 | 0.7 | 14.6 | 0 of 20 (max 4.7) | 6.04 | the transit is 2.9 ± 0.8 times deeper in the 10-min full-frame light curves (sectors 44-47) than in the 2-min ones (71-72), where it is barely seen. Faint star, 28 % of the light from others. Only the 5 full-frame transits are measured |
| TOI-4943.01 | 8.02 | 9.0 | 13.0 | 39 | 38 | 0.0 | 20.3 | 0 of 20 (max 8.2) | 7.00 | the three transits of sector 65 are 19,100-21,500 ppm deep, the eleven of sectors 99-102 ~27,500 ppm (2-min data in both). 52 % of the light from other stars |
| TOI-1985.01 | 30.79 | 23.8 | 10.0 | 39 | 7.5 | -0.6 | 29.0 | 0 of 20 (one fake at 53 fails the jackknife) | 7.95 | TFOP: double-lined spectroscopic binary, V-shaped eclipse |
| TOI-4977.01 | 7.70 | 14.6 | 12.5 | 32 | 26.8 | 0.3 | 24.2 | 0 of 20 (max 6.5) | ½ 11.50 | the three transits of sector 64 are 28,100-29,100 ppm deep, the other sectors average 31,000-33,700 ppm (2-min data in sector 64). 25 % of the light from other stars |
| HD 207897 b (TOI-1611.01) | 16.20 | 2.3 | 7.6 | 25 | 4.5 | -0.5 | 35.0 | 1 of 20 (max 5.4) | 13.02 | the least explained. The full fit needs a moon of 0.24 planet masses at 91 g/cm3, i.e. the evidence is in the transit times (shifts of up to 8 min between sectors; calibrated timing p = 0.04). Aligned, 4.5 is left (4.0 without the strongest transit, -1.2 in the first run's sampler run), spread thinly over 22 transits, all inside the transit. Not credible without moon dips beside the transit |
| TOI-4260.01 | 5.46 | 8.6 | 12.2 | 25 | 5.8 | 0.0 | 43.8 | 0 of 20 (max 3.2) | 5.95 | the full-frame transits (30-min sector 9, 10-min sector 36) are 4,000-4,400 ppm deep, the 2-min ones ~6,700 ppm: a product mismatch (0.86 ± 0.08) below the dilution correction's 3-sigma threshold |
| TOI-3586.01 | 11.32 | 12.8 | 12.4 | 25 | 12.5 | -0.4 | 8.3 | 1 of 20 (max 3.5) | 7.02 | the transits of sector 75 are ~33,300 ppm deep, those of sector 82 ~28,700 ppm (2-min data). 27 % of the light from other stars |
| TOI-162.01 | 7.76 | 15.6 | 11.7 | 16 | 18.6 | -0.1 | 16.7 | 0 of 20 (one fake at 29 fails the jackknife) | no (7.58) | 9 transits in three products (30-min sector 1, 10-min sector 28, 2-min sector 92) whose depths differ by up to 20 % (21,500-25,900 ppm) |
| TOI-5816.01 | 20.42 | 12.8 | 11.3 | 9.6 | 37.0 | -0.3 | 12.9 | 1 of 20 (max 4.2) | 12.04 | the two 30-min full-frame transits (sectors 14-15, scaled for dilution) have a flatter bottom than the 2-min ones; 2.3-solar-radius A star. A new signal: the cadence fix restored two of its transits |
| Kepler-14 b (TOI-1267.01) | 6.79 | 12.7 | 11.6 | (durations) | | | | | | 3 of 40 transits carry it, and the largest timing offsets come with the largest duration changes (Spearman rho = 0.75): distorted transits. A moon's timing and duration changes peak a quarter of its orbit apart. Its timing variations are too large for any moon |
| TOI-2897.01 | 12.00 | 8.0 | 13.3 | (timing) | | | | | | the 7 transits in 10-min full-frame data are 14 % shorter and 7 min earlier on average than the 2-min and 30-min ones: one data product |
| TOI-1751 b | 37.47 | 3.0 | 8.8 | (timing) | | | | | | largest timing offsets with the largest duration changes (rho = 0.65), as in the first run |
| TOI-5171.01 | 15.78 | 10.8 | 13.4 | (timing) | | | | | | 4 transits; durations vary from -18 % to +31 %, a moon allows at most 7 % |

The planet-only fakes are constant-depth copies of the transit: they test the star's noise, not changes of the
transit from sector to sector or between data products. Where the real signal beats every fake, the review
figures (`figures/review_<pid>.png`: the transits that add most to the moon evidence, with the planet-only and
planet+moon fits) and the per-sector depths show which change it is. None of the 16 has a moon dip beside the
transit. Depth diagnostics: `survivor_depth_diagnostics.csv` (none above the 5-sigma flags).

## A free transit depth per sector (added after the review)

Each sector, and each data product within it, removes the light of neighbouring stars with its own aperture and
contamination estimate, so one planet's transit comes out deeper in some sectors than in others. Pandora fitted
such steps with a moon whose period divides the planet's: it then sits in the same place at every transit of a
sector. In the `depth` rerun a depth factor a_g per (sector, cadence) group multiplies the transit in both models,
flux = 1 - a_g (1 - model), and is integrated out in closed form (it enters linearly, so the sampler gets no extra
parameters). A depth step then no longer counts as a moon; a moon's own dips and timing shifts are not depth
factors and stay. With the factors held fixed it reproduces Pandora's likelihood to 1e-15 and its detection
exactly.

**Prior** (`depth_scatter_groups.csv`, `scripts/depth_scatter.py`): the transit depth of every sector group of 303
random planets with transit SNR > 30 (2,581 groups), measured on the light curve the moon tests see. A core of
0.6 % added in quadrature to 0.073 (1 - c) / c (c = CROWDSAP; QLP, which has no CROWDSAP: 1.9 %), plus 4.1 % of
groups in a tail 25 % wide. This mixture fits the measured depths far better than one Gaussian (ln L higher by
226). A single Gaussian is ruled out by the measured depths: it predicts 0.3 % of groups beyond 3 sigma where 1.6 %
are. The tail is loosely set, so the verdicts the test decides were rechecked with every prior the depths allow:
the ends of the 95 % ranges of the tail's width (0.21-0.32) and weight (2.6-5.6 %), each with the other parameters
refitted (`depth_prior_range.json`, `scripts/depth_prior_range.py`), and the mixture fitted to groups with two or
more transits only (13 % of groups in a 6.8 % tail).

**Cost** (`depth_rerun_e2e.csv`): of the 36 end-to-end injected moons with a Pandora signal, 32 keep it; none of
the 10 that pass every other test is lost. **What it removes, on known false moons**
(`fpr_depth_matched_depthtest.csv`): of the 74 false moons that the depth-matched fakes below make from sector depth
steps alone, it removes 68 (92 %); the 6 left keep a weakened signal (e.g. ln B 68 -> 16, 96 -> 49).

| Signal | ln B | free depth | >= 2 transits prior | tail at its 95 % ends | depth-matched fakes: false moons (as strong) | depth factors of the planet-only fit |
|---|---|---|---|---|---|---|
| TOI-3410.01 | 144 | **1.1** | **2.5** | **0.6 to 2.5** | 0 of 20 | full-frame sectors 33-35: 0.59-0.71 |
| TOI-131.01 | 110 | 110 | 94 | | | within 3 % |
| TOI-4492 b | 84 | 117 | 84 | | | within 2 % |
| TOI-5414.01 | 54 | 16.3 | 63 | | 9 of 20 (0) | 2-min sectors 60, 71, 72: 0.06-0.41 (the transit is barely seen there) |
| TOI-4943.01 | 39 | 3.7 | **0.6** | 1.1 to 3.3 (3 of 4 remove) | 20 of 20 (7) | sector 65: 0.73, sector 38: 0.86 |
| TOI-1985.01 | 39 | 25.1 | 12.2 | | | sectors 63-64: 1.16-1.19 |
| TOI-4977.01 | 32 | **0.0** | **0.6** | **-0.7 to 2.3** | 20 of 20 (14) | sector 64: 0.875 |
| HD 207897 b | 25 | 28.3 | 26.6 | | | sectors 40, 52: 0.83-0.86 |
| TOI-4260.01 | 25 | **1.9** | **3.1** | **1.1 to 1.7** | 1 of 20 (0) | full-frame sectors 8, 9, 36: 0.60-0.77 |
| TOI-3586.01 | 25 | **0.0** | **-1.6** | **-0.2 to 0.1** | 16 of 20 (3) | sector 75: 1.08, sector 82: 0.96 |
| TOI-162.01 | 16 | 16.0 | 15.3 | | 8 of 20 (3) | within 1.3 % |
| TOI-5816.01 | 9.6 | **-0.3** | **-0.4** | **-1.9 to -1.1** | | 2-min sectors 55, 56, 75: 1.19-1.27 |

Bold: no longer a candidate (ln B < 3 or the jackknife fails). Tail at its 95 % ends: the range of ln B over the
four priors with the tail's width or weight at an end of its range, run for the signals the test removes or nearly
removes. All 5 removals hold under every prior the measured depths allow. Only a single Gaussian, which they rule
out, would keep TOI-3410.01 and TOI-4260.01 (ln B 3.2 and 5.8): their full-frame sectors must drop to 0.6-0.77 of
the 2-min depth, which only a tail allows (`depth_rerun_survivors_gauss.csv`). TOI-4943.01 sits at the threshold:
the adopted prior keeps it (3.7), 4 of the 5 other allowed priors do not (0.6-2.9); at this level the sampler's
scatter is about 1. All 5 removed fit a moon locked to the planet (TOI-4977.01 at a half-integer ratio).

**Depth-matched fakes** (`fpr_depth_matched.csv`; `scripts/planet_only_fpr.py` with `FPR_DEPTH_MATCH=1`): the same
20 planet-only fakes per planet, but each given the real transit's depth in every sector, as measured by per-transit
fits. They answer why the constant-depth fakes made no false moons on these crowded stars: with the real depths
they do, as strong as the real signal for TOI-4943.01, TOI-4977.01, TOI-3586.01 and TOI-162.01. They do not
reproduce TOI-3410.01, TOI-4260.01 and TOI-5414.01: there the full-frame transits differ from the 2-min ones in
shape as well as depth, and the free depth absorbs only part of it. TOI-162.01 is the reverse case: fakes with its
per-transit depths reach it, and the free depth removes 6 of those 8 false moons, but not the real signal (its planet-only fit keeps the three products
within 1.3 % of one depth, while per-transit fits put the 30-min sector 8 % deeper); the difference between the
two depth measures is not resolved.

## Moons locked to the planet

A moon's period has no reason to be a whole fraction of its planet's: for injected moons that Pandora finds (Kepler
end-to-end injections, 98), the fitted period divides the planet's to within 5 % of an integer 11 % of the time
(10 % by chance). For the real Pandora signals it does so far more often, and more often the stronger the signal:

| | Signals | Locked (within 5 % of an integer ratio) |
|---|---|---|
| Kepler injected moons found by Pandora | 98 | 11 % |
| TESS Pandora signals, ln B 3-10 / 10-30 / > 30 | 112 / 79 / 106 | 23 % / 41 % / 46 % |
| Kepler Pandora signals, ln B 3-10 / 10-30 / > 30 | 187 / 109 / 170 | 24 % / 36 % / 39 % |
| Survivors: TESS / Kepler | 12 / 12 | 58 % / 42 % |

A locked moon is in the same place at every transit, or drifts slowly from sector to sector: it lets Pandora model
something that is the same in every transit (the transit's shape) or that changes slowly (the depth from sector to
sector, as above). False moons from planet-only fakes lock no more often than chance on the Kepler survivors (3 of 26, `results_kepler2/fpr_lock_check.csv`), but on TOI-4492 b, whose star oscillates, 5 of 15 lock and 6 more sit at a half-integer (`fpr_lock_check.csv`): locking marks a signal that repeats from transit to transit (the transit itself, or a coherent stellar signal), which a moon's random phase does not. This was found after looking at the survivors, so it is reported as a diagnostic,
not used to reject; as a rule it would cost about 11 % of real moons.

## The first run's survivors and the shortlist

- **First-run survivors** (`results_all/`, 8 after the first round of rule changes): TOI-1985.01, TOI-162.01,
  TOI-5171.01 and TOI-1751 b pass again (above). TOI-1874.01 (TFOP: single-lined binary) is now rejected by a
  detrending rerun (SAP flux: ln B -0.4); TOI-6149.01 and TOI-5575.01 vanish without their two strongest transits;
  TOI-5589.01's moon sits at its size limit with wider priors.
- **The shortlist** (the 17 signals set aside on data-quality grounds and retried by hand, artifact "TESS Exomoon
  Shortlist"): TOI-3410.01 and TOI-4492 b pass (above). TOI-1130 c, TOI-1136 d and HD 28109 d are known TTV
  planets; TOI-7107.01 has a transit shallower than the planet alone; TOI-7520.01 vanishes without its two strongest
  transits; TOI-7890.01 has its moon at the size limit; TOI-6293.01 and TOI-7608.01 a background feature in the
  moon zone. Both TOI-7107.01 and TOI-7520.01 are also mostly full-frame data.
- **12 new survivors**: 7 had been rejected only by rules that changed (crowding and the momentum dump are now
  cautions: TOI-4492 b, TOI-3410.01, TOI-2897.01; timing flags now act on their channel only: TOI-5414.01,
  Kepler-14 b; the moon-aware depth-step test: TOI-4943.01, TOI-4977.01). 4 now pass a rerun that rejected them:
  HD 207897 b (aligned refit without the strongest transit: -1.2 in the first run, 4.0 with the sampler retry, so
  the sampler's scatter at this level is large), TOI-4260.01 (refit without the strongest transit 2.7 -> 11.5,
  sampler retry), TOI-131.01 (aligned 1.2 -> 6.0) and TOI-3586.01 (ln B 6.8 -> 24.8), both re-searched with the
  low-mass fit windows. TOI-5816.01 is new (cadence fix).

## Caveats

- **Targeted search:** known planets and TOIs only; catalog ephemerides that miss the transits lose the planet
  (large-TTV systems such as TOI-216).
- **Rules revised after the first run:** tuned on the Kepler injections and fakes, but made after the first TESS
  run's results were known. They let 12 more signals through to the review; none is credible.
- **Crowded stars:** 7 of the 16 survivors have at least a quarter of their aperture's light from other stars.
  Crowding is a caution now (it rejected 17 of 29 Kepler injected moons). The free-depth test now allows for
  contamination changes between sectors, at the cost measured on the injections; with one or two transits per
  sector a moon's depth change and a contamination change remain hard to tell apart.
- **The planet-only fakes** ran on the 12 Pandora survivors only (20 each). The constant-depth fakes cannot
  reproduce changes between sectors or data products; the depth-matched fakes (7 crowded survivors) can.
- **The free-depth test is post hoc:** added after the review; its prior comes from ordinary planets and its cost
  from the injections. Its 5 removals hold under every prior the measured depths allow; TOI-4943.01 is kept by the
  adopted prior only narrowly.
- **Sensitivity:** the end-to-end injections cover 32 planets; per cell of moon size the numbers are 33-62
  injections, so the percentages are uncertain by several points.
- **Mixed data products:** depths are rescaled to the 2-min SPOC depth only when the products disagree by more than
  3 sigma and 5 %; smaller mismatches (TOI-4260.01) stay in the data, and the free-depth test allows for them.

## Files

- `search_results.csv`, `search_results_ranked.csv`: every planet; `candidates.csv`: the 558 signals with every
  rerun, the flags, cautions, `survives`, `strong`, `untestable`; `vetting_raw.csv`.
- `search_lowmass_rerun.csv`, `first_pass_check.csv`, `search_clipfix_rerun.csv`: the re-searched planets.
- `fpr_survivors_final.csv`: planet-only fakes; `fpr_lock_check.csv`: more fakes, with the fitted moon period;
  `survivor_depth_diagnostics.csv`; `survivor_moon_orbits.csv` (best-fit moon orbit against the planet's size).
- `e2e_targets.csv`, `e2e_injections.csv`: end-to-end injections.
- Free-depth test: `depth_scatter_groups.csv` and `depth_prior_range.json` (prior and its 95 % range),
  `depth_rerun_survivors.csv` (and `_n2`, `_range_*`: the other allowed priors; `_gauss`: the rejected single
  Gaussian), `depth_rerun_e2e.csv` (injected moons); `fpr_depth_matched.csv`, `fpr_depth_matched_depthtest.csv`
  (depth-matched fakes, and the free-depth test on their false moons); `dil_sector_signals.csv`,
  `dil_sector_e2e_controls.csv`, `e2e_injections_dilsector.csv` (sector-mode correction, tried first).
- `*_before_<step>.csv`: each table before the step that changed it (final, clipfix).
- `figures/`: sample, funnel, and a candidate and review figure per survivor.
