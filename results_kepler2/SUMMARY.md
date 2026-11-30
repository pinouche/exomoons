# Exomoon search in Kepler data — final run (quarters 0-17, 2009-2013)

This is the final Kepler run (`EXOMOONS_RUN=kepler2`). It replaces the first run (`results_kepler/`, kept as a
record) after two pipeline bugs were fixed, the screening rules were revised on injected moons, and the
sensitivity was measured end to end. Every change since the first run is listed under "What changed".

## Result

**No credible exomoon.** 2,781 Kepler planets and candidates were searched. 529 triggered at least one of the
four tests; 13 pass every rejecting test, and 2 of those also show moon evidence beside the planet's transit.
Looked at one by one, none of the 13 is a moon: each is explained by noise of its own star (its planet-only
fakes reach it), by transit-to-transit changes that no moon makes (a steady depth drift, a few much deeper
transits, large timing variations), by stellar pulsations, or is too weak and lies inside the planet's transit
only. Kepler-318 c, the first run's closest call, came from a data-cleaning bug and is now rejected.

## What changed since the first run

| Change | Why | Effect |
|---|---|---|
| Per-transit fits need 8 points, not 20 | the 20-point minimum was a TESS 2-min setting: at Kepler's 29.4-min cadence it dropped every transit shorter than ~3.3 h | timing tests on 1,168 planets instead of 994; 14 new signals, 2 gone |
| First-pass cadence rejection keeps runs longer than 1 h | on fast-varying stars the first-pass trend lags beside the masked transits; whole hours of good data were cut there, and Pandora's detrending turned the holes into moon-like dips (found in the Kepler-318 c deep-dive, `results_kepler/k318c/`) | 185 planets changed (7 %), and 62 % of them had a signal against 21 % overall: the bug made signals. 5 of 24 survivors gone, Kepler-318 c among them |
| Sampler retry | a rerun that would reject a signal is repeated at Pandora's 0.999 recall preset (7 nested-sampling runs) | end-to-end injections: real moons were lost to unlucky sampler runs |
| Wide-prior refit | a search fit at a planet prior edge is refitted with wider planet priors, and all its reruns use them | prior edges no longer reject by themselves |
| Rule changes (below) | tuned on injected moons and planet-only fakes, before looking at the real survivors | with the fixes above: completeness 8 % -> 12 % |
| Cancel-rule fix | the rule that stops a signal's remaining reruns once one rejects it still rejected every prior edge; signals with only a planet+moon edge lost all later reruns and then passed untested | 5 of 18 survivors gone; end-to-end injections rerun |
| 13 more Kipping et al. (2022) targets | 9 non-KOIs and 2 KOIs dispositioned FALSE POSITIVE, plus 2 second planets of KOI stars, from transit events in the light curves | 69 of their 70 cool giants searched (KIC 10403228.02 shows one clear event only); none passes |
| Planet-only fakes get their own first pass | the fakes reused the cadence rejection made around the real transits, so they never got the holes | the first run's "beats all 100 fakes" for Kepler-318 c was unfair |

The rule changes, all decided on end-to-end injections and planet-only fakes (the user asked whether some tests
were too strict):

- **Aligned test:** rejects only when the moon transit is lost once each transit's timing and duration are
  taken out. Its refit without the strongest transit is judged separately: ln B >= 2.8, the value that keeps
  90 % of the injected moons that pass every other test (28 of 31; the first run's 3.0 kept 25).
- **Prior edges:** only a planet-only fit still at an edge with wider priors rejects (it understates the
  planet-only evidence and so inflates ln B); a planet+moon fit at an edge is held back by the prior.
- **Channel-scoped flags:** "TTVs / TDVs too large for any moon" and the stacking-edge flags reject only the
  channel they concern when another channel holds the signal.
- **Centroids:** a centroid shift in the moon zone rejects only if it follows the flux there (Bryson et al.
  2013), not stellar-variability wander.
- **Depth steps:** an F-test of the depth differences between quarters against the scatter within quarters
  (a moon deepens transits at random); the formal-error chi^2 flagged 10 of 102 injected moons.
- **Cautions, not rejections:** crowding (CROWDSAP < 0.9) and a momentum dump at the strongest transit.
- **Two-transit planets:** with fewer than two transits left once the strongest is dropped, the refits test
  nothing; such signals go to a "cannot be tested" tier instead of being rejected (none this run).

Recorded but not used to reject (they were added after looking at the survivors): the transit depth by Kepler
season (contamination repeats every 4 quarters) and a steady depth trend.

## What was searched

| Step | Planets |
|---|---|
| Searched (P >= 10 d, cool giants, benchmarks, Kipping et al. 2022 targets) | 2,781 on 2,328 stars |
| Fully analysed (transits found, SNR >= 7) | 2,528 |
| Moon tests run | 2,516 |
| Timing and duration tests | 1,168 |
| Stacking test | 1,117 |
| Signal in at least one test | 529 (Pandora 466, TTV 113, TDV 61, stacking 17) |
| Pass every rejecting test | 13 |
| ... and show moon evidence beside the planet's transit | 2 |
| **Credible after false alarms and review** | **0** |

Timing errors calibrated on 485 single-planet systems: x2.54 (times), x1.94 (durations).

## The screening funnel

Each signal is counted at the first stage that rejects it (`figures/screening_funnel.png`):

| Stage | Left |
|---|---|
| Signals | 529 |
| Quick checks (centroid, background, physical limits, known TTV planets) | 279 |
| Depths no moon explains | 220 |
| Prior edges (wide-prior refit) | 145 |
| Aligned test | 67 |
| Refits without the strongest transits | 48 |
| Detrending windows, cosine filter, SAP flux, seeds | 29 |
| Simultaneous GP noise model | 13 |
| Moon also seen beside the planet's transit | 2 |

## Sensitivity: end to end

257 moons injected into 31 real light curves (moon radii 1-6 Earth radii at 0.1, 0.25 and 0.45 Hill radii),
each run through the whole search, signal selection and screening (`e2e_injections.csv`,
`figures/end_to_end_completeness.png`):

| Moon radius (Earth radii) | 1 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|
| Signal in any test | 31 % | 33 % | 60 % | 51 % | 62 % |
| Passes the screening | 1 % | 6 % | 18 % | 24 % | 38 % |
| ... and seen beside the planet | 0 % | 0 % | 9 % | 14 % | 29 % |

Overall 12 % of injected moons pass (6 % with evidence beside the planet). Rules that reject injected moons alone:
the aligned test 12, the two-transit drop 7, the planet-only prior edge 6 (all on one target, KOI-7879.01, whose
transit gives a/R* = 237 against 34 from its catalog star: its planet-only fit cannot reach the data's shape), the
moon at its size limit 5, "rests on one transit" 3. Moons around known TTV planets cannot pass (26 injections).
Two low-mass cool giants (KOI-1466.01, KOI-3263.01), whose fit windows were too narrow in the first run's
injections, were injected again with the fixed windows (`injections_lowmass_giants.csv`): Pandora recovers 70 % of
81 moons (first run 74 %), all of 4-6 Earth radii, none of the 2 controls fires. The narrow windows had not
lowered the recovery measurably.

## The 13 signals that pass every rejecting test

Planet-only fakes: the planet's own transit, without a moon, placed at random other times of the real light curve
(each fake with its own first-pass cadence rejection); "false moons" are fakes that Pandora calls a moon.

| Signal | P (d) | R (R_earth) | Kp | ln B | aligned | beside transit | GP | false moons from the planet alone | Verdict |
|---|---|---|---|---|---|---|---|---|---|
| KOI-1772.01 | 120.0 | 15.1 | 15.6 | 2197 | 1487 | -0.8 | 1976 | 0 of 20 | depth drifts 31,000 -> 51,000 ppm over 4 years, with large TTVs and TDVs: the orbit's tilt changing under a companion's pull |
| KOI-868.01 | 236.0 | 10.6 | 15.2 | 1812 | 16.9 | 4.2 | 1816 | 15 of 120; 17 reach 16.9 | timing variations of -35 to +40 min; what is left once they are taken out is ordinary for this star |
| KOI-2691.01 | 97.4 | 3.0 | 15.0 | 91 | 87 | 84 | 170 | 12 of 20 (up to 81) | variable K dwarf: its own noise makes such signals |
| KOI-1103.01 | 90.1 | 7.1 | 15.0 | 49 | 10.7 | -0.5 | 87 | 0 of 20 | two late transits 1.4-2x deeper than the others; 42 % of the aperture's light from other stars |
| KOI-1255.01 | 78.9 | 11.9 | 15.9 | 48 | 54.5 | -0.3 | 25.6 | 6 of 20 | the three season-2 transits are the deepest of 15 (chance ~1 %), as season-dependent contamination would do; 73 % of the light from other stars |
| KOI-6464.03 | 541.7 | 3.4 | 13.7 | 41 | 8.6 | 16.2 | 68 | 5 of 20, all stronger (up to 798) | 3 transits; the fit rests on a few points 10x deeper than the transit |
| KOI-280.01 (Kepler-1655 b) | 11.9 | 2.2 | 11.1 | 22 | 16.5 | 2.0 | 20.1 | 8 of 20 | inside the transit only; depth steps 4.9 sigma between quarters, 4.7 by season |
| KOI-802.01 | 19.6 | 13.6 | 15.6 | 15 | 8.9 | -2.6 | 6.5 | 1 of 20 | noise-like bumps inside the transit |
| KOI-2768.02 (Kepler-404 c) | 14.8 | 1.6 | 15.2 | 15 | 5.3 | 5.2 | 11.2 | 0 of 20 | 220-ppm transit; single transits look missing at 4.4 sigma |
| KOI-2613.01 | 51.6 | 2.4 | 16.0 | 7.8 | 14.2 | -0.4 | 8.0 | 0 of 20 | weak, inside the transit only; single transits missing at 4.3 sigma |
| KOI-3072.01 | 24.3 | 1.9 | 15.6 | 7.4 | 13.7 | 0.7 | 3.4 | 0 of 20 | weak; the early transits are shallower (4.6 sigma) |
| KOI-2696.01 | 96.5 | 9.1 | 13.0 | 5.6 | 8.9 | 0.0 | 3.1 | 15 of 20, 8 stronger | pulsating 2.7-solar-radius F star |
| KOI-8089.01 | 141.4 | 41.5 | 12.8 | (TTV only) | | | | | 41.5 Earth radii on a 15-solar-radius giant: most likely timing noise from the giant's granulation |

The planet-only fakes are constant-depth, on-schedule copies of the transit: they measure the star's noise, not
transit-to-transit changes. Where the real signal beats every fake, the review figures
(`figures/review_<pid>.png`: each transit with the planet-only and planet+moon fits) show which change it is.
KOI-868.01 is a moon candidate from the literature; KOI-1772.01 is one of Kipping et al. (2022)'s 70 targets.

## Moons locked to the planet (diagnostic)

Found while reviewing the TESS survivors, after the screening rules were fixed, so it is recorded and rejects
nothing. A moon's period has no reason to be a whole fraction of its planet's, and for injected moons that Pandora
finds the fitted period divides the planet's to within 5 % of an integer 11 % of the time (98 moons; 10 % by
chance). False moons from planet-only fakes do the same: 3 of 26 (12 %; `fpr_lock_check.csv`, 60 more fakes on
KOI-1255.01, KOI-2691.01, KOI-2696.01, KOI-280.01 and KOI-6464.03 with the fitted period recorded). Real Pandora
signals are locked far more often: 24 % at ln B 3-10 (187), 36 % at 10-30 (109), 39 % above 30 (170), and 5 of the
12 Pandora survivors: KOI-1772.01, KOI-280.01, KOI-2768.02, KOI-2613.01 and KOI-3072.01, the ones with a steady
depth drift, depth steps between quarters, or missing and shallow transits. A locked moon sits at the same place
at every transit, or drifts slowly between quarters: it lets Pandora model the transit's shape, or slow depth
changes that the constant fakes do not have. As a rule it would cost about one real moon in nine.

## Benchmarks

| System | This run |
|---|---|
| Kepler-1625 b | ln B -0.1, no signal |
| Kepler-1708 b | ln B -0.5, no signal |
| Kepler-1513 b | ln B 46 from its TTVs; rejected (no moon transit once aligned; known TTV planet) |
| Kepler-150 f | ln B 4.7; not robust to detrending, gone with wider priors |
| KOI-3761.01 | rejected (moon at its size limit with wider priors) |
| Kepler-318 c (KOI-1779.02) | ln B 88 after the cadence fix (398 before); rejected by the simultaneous GP |

## First-run survivors

Kepler-318 c: rejected (above). Kepler-636 b (KOI-652.01): rejected by "rests on one transit" at ln B 2.78
against the threshold 2.8 (15 of 30 fakes gave a moon in the first run). KOI-2691.01, KOI-2613.01, KOI-3072.01 and
KOI-8089.01 still pass. The others passing now were rejected in the first run by a refit without their strongest
transits (KOI-1255.01, KOI-280.01, KOI-802.01; the sampler retry keeps them), by "rests on one transit" at the
old threshold 3.0 (KOI-868.01, KOI-1103.01, KOI-2768.02), by a prior edge (KOI-6464.03) or by a seed
(KOI-2696.01).

## Caveats

- **Targeted search:** known KOIs and confirmed planets (P >= 10 d) plus Kipping et al. (2022)'s targets;
  long-cadence data only.
- **Rules revised after the first run:** the changes were tuned on injections and fakes, but they were made after
  the first run's results were known. They raise completeness from 8 % to 12 % and let 9 more signals through
  to the review; none of those is credible.
- **Small numbers:** the "rests on one transit" threshold rests on 31 injected moons; KOI-652.01 sits 0.02 below it.
- **Moons around known TTV planets** cannot pass, and two-transit planets can only reach the "cannot be tested"
  tier.
- **The planet-only false-alarm test** ran on the 13 survivors only (20 fakes each, 120 for KOI-868.01).

## Files

- `search_p10.csv` / `search_results.csv`: every searched planet; `search_results_ranked.csv`: with signal selection.
- `candidates.csv`: the 529 signals with every rerun, the flags, cautions, `survives`, `strong`, `untestable`.
- `first_pass_check.csv`, `search_clipfix_rerun.csv`: planets the cadence fix changes, and their new search rows.
- `e2e_injections.csv`, `e2e_scored.csv`, `e2e_summary.csv`, `e2e_flag_counts.csv`, `e2e_aligned_drop1_calib.csv`.
- `fpr_survivors_final.csv`, `fpr_koi868_more.csv`, `fpr_lock_check.csv`: planet-only fakes; `survivor_depth_diagnostics.csv`;
  `survivor_moon_orbits.csv` (best-fit moon orbit against the planet's size and Roche limit).
- `*_before_<step>.csv`: each table before the step that changed it (clipfix, cancelbug, k22second).
- `figures/`: sample, funnel, end-to-end completeness, and a candidate and review figure per survivor.
