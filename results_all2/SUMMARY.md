# Exomoon search in the full TESS archive — final run (sectors 1-108)

This is the final TESS run (`EXOMOONS_RUN=all2`). It replaces the first full-archive run (`results_all/`, kept as
a record) and brings TESS to the standard of the final Kepler run (`results_kepler2/`): the same two bug fixes,
the same screening rules (revised on injected moons, before the real survivors were looked at), every rerun on
every signal, fair planet-only fakes, and an end-to-end measurement of the sensitivity. Every change since the
first run is listed under "What changed".

## Result

**No credible exomoon.** 6,515 TESS planets and candidates were fully analysed; 2,729 have room for a moon and
went through all four tests. 558 triggered at least one test; 16 pass every rejecting test, and none of them
shows moon evidence beside the planet's transit. Looked at one by one, none of the 16 is a moon:

- **7 come from transits that are shallower in one sector or one data product than in the others**, all on
  crowded stars or across data products (TOI-3410.01, TOI-5414.01, TOI-4943.01, TOI-4977.01, TOI-4260.01,
  TOI-3586.01, TOI-162.01). A moon deepens transits at random; it does not make all transits of one sector
  shallower. Their planet-only fakes give no such signal: they measure the star's noise, not these changes.
- **TOI-4492 b is its star's noise**: all 20 of its planet-only fakes give a false moon, 15 of them stronger.
- **TOI-131.01** is a grazing transit with a slow timing drift (ExoFOP: once retired as a blended eclipsing
  binary); **TOI-1985.01** is a double-lined spectroscopic binary (TFOP).
- **TOI-5816.01** comes from two 30-min full-frame transits whose shape differs from the 2-min ones.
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

The rule changes are the Kepler run's (`results_kepler2/SUMMARY.md`): the aligned test judged separately from its
refit without the strongest transit (ln B >= 2.8); only planet-only prior edges reject; channel-scoped timing and
stacking flags; centroid shifts must follow the flux; a moon-aware depth-step test; crowding (CROWDSAP < 0.9)
and a momentum dump at the strongest transit are cautions, not rejections. "Mostly full-frame-image data" stays
rejecting for TESS (the Kepler injections say nothing about it); no signal is rejected by it alone.

## What was searched

| Step | Planets |
|---|---|
| Data in sectors 1-108 (ExoFOP TOIs without false positives, NASA Exoplanet Archive transiting planets) | 9,727 on 8,473 stars |
| Fully analysed (at least 3 transits with data, transit SNR >= 7) | 6,515 |
| Moon tests run (room for a long-lived moon) | 2,729 |
| Timing and duration tests | 1,946 |
| Stacking test | 2,626 |
| Signal in at least one test | 558 (Pandora 297, TTV 190, TDV 207, stacking 57) |
| Pass every rejecting test | 16 |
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
flag 1 each. "Mostly full-frame-image data", kept rejecting for TESS, rejected no injected moon.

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
  Crowding is a caution now (it rejected 17 of 29 Kepler injected moons), so the review carries the weight: a moon
  around a crowded star cannot be told apart from a contamination change with one or two transits per sector.
- **The planet-only fakes** ran on the 12 Pandora survivors only (20 each). They cannot reproduce changes between
  sectors or data products.
- **Sensitivity:** the end-to-end injections cover 32 planets; per cell of moon size the numbers are 33-62
  injections, so the percentages are uncertain by several points.
- **Mixed data products:** depths are rescaled to the 2-min SPOC depth only when the products disagree by more than
  3 sigma and 5 %; smaller mismatches (TOI-4260.01) stay.

## Files

- `search_results.csv`, `search_results_ranked.csv`: every planet; `candidates.csv`: the 558 signals with every
  rerun, the flags, cautions, `survives`, `strong`, `untestable`; `vetting_raw.csv`.
- `search_lowmass_rerun.csv`, `first_pass_check.csv`, `search_clipfix_rerun.csv`: the re-searched planets.
- `fpr_survivors_final.csv`: planet-only fakes; `fpr_lock_check.csv`: more fakes, with the fitted moon period;
  `survivor_depth_diagnostics.csv`; `survivor_moon_orbits.csv` (best-fit moon orbit against the planet's size).
- `e2e_targets.csv`, `e2e_injections.csv`: end-to-end injections.
- `*_before_<step>.csv`: each table before the step that changed it (final, clipfix).
- `figures/`: sample, funnel, and a candidate and review figure per survivor.
