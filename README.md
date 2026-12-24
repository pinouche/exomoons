# Searching for exomoons in Kepler and TESS light curves

The largest score in our final sample came from **Kepler-90 h**. A planet with a moon fit the observations far better than a planet on a fixed schedule. But Kepler saw just three transits. Letting the planet arrive early or late explained about 97% of the improvement in fit, and a neighboring planet can account for those shifts.

That distinction drives this project. A moon can move a planet and cast its own shadow. When a model favors a moon, **which of those effects is actually in the data?**

We searched 12,978 entries in the Kepler and TESS archives. Nineteen signals survived the completed screening batches. Six favored a planet-plus-moon light-curve model. **None of the six gives us convincing evidence for an exomoon after follow-up.** The most informative cases show how transit timing, gaps in the observations and stellar activity can produce striking scores.

[Screening results for all 19 signals](reports/archive_study_2026-12-24/screening_survivors.csv) · [Pipeline, reference runs and tests](PIPELINE.md) · [Methods audit](audit/REPAIRS.md)

## What we searched

The first pass covered every target with archived photometry in our two mission inventories, including earlier negative results. Each entry represents a planet or planet candidate observed by one mission. A system can appear in both archives.

| December 2026 reanalysis | Kepler | TESS |
|---|---:|---:|
| Entries searched | 3,251 | 9,727 |
| Entries with a planet–moon evidence measurement | 2,918 | 2,424 |
| Catalogued as confirmed planets | 1,869 | 4,665 |
| Confirmed planets triggering at least one test | 355 | 175 |
| Primary group screened | 289 | 123 |
| Primary group survivors | 6 | 10 |
| Secondary group selected | 66 | 52 |
| Secondary group survivors | Unresolved | 3 |

The table shows overlapping counts. For example, an unconfirmed planet could receive an evidence measurement. Many entries had too few usable observations, a weak transit or too little room for a stable moon under our assumptions. A missing measurement tells us little about the presence of a moon.

We prioritized confirmed planets with at least three well-measured transits, enough room for a moon and no recorded crowding or catalogue warning. Other confirmed signals went into a secondary group with the same screening rules. We set aside 535 signals around unconfirmed targets.

Both primary groups finished, leaving **16 survivors among 412 signals**. TESS finished its secondary group as well. We stopped the search on 24 December before the Kepler secondary group produced a final table. We count all 66 of those entries as unresolved. The 19 survivors come from 464 signals with completed screening.

## How to read a moon score

For each usable light curve, we fitted the planet's orbit and transit shape, masked other known transits and estimated how the star's brightness varied around each event. We looked for changes in transit time or duration, extra dimming when many transits were stacked, and a better fit from a planet and moon moving together.

The last test uses Pandora to compare two models. We report **ln B**, the natural logarithm of the Bayesian evidence for a planet plus a moon divided by the evidence for a planet alone. Each model averages over its allowed parameters. Positive values favor the moon model under those assumptions. Our initial photometric screen required ln B ≥ 3 and checked whether the evidence was consistent across transits.

A high score can come from a poor description of the planet alone. We therefore changed the detrending, checked alternative photometry where available, varied transit depths and repeated fits with different random seeds. Three additional questions help interpret the six photometric survivors.

- **Good transits.** Does the preference remain when we align events with reliable timing measurements and fit a moon with little mass? This also changes the model and reduces the available data.
- **Flexible timing.** What happens when both models can shift each transit independently? This gives the planet-only model more freedom, though it can also absorb a real moon's gravitational effect.
- **Outside transit.** Is there evidence for a separate shadow when we exclude the planet's own transit?

| Planet | Good / observed transits | First look | Good transits | Flexible timing | Outside transit |
|---|---:|---:|---:|---:|---:|
| Kepler-90 h | 3 / 3 | 592.31 | 14.38 | 3.38 | −0.53 |
| Kepler-89 e | 5 / 11 | 34.76 | 0.73 | −0.52 | −0.21 |
| Kepler-1657 b | 6 / 8 | 13.36 | −1.05 | 17.77 | −1.19 |
| TOI-1859 b | 14 / 15 | 175.09 | −1.38 | 3.27 | −2.06 |
| HD 207897 b | 20 / 22 | 30.96 | 2.32 | −1.09 | −0.47 |
| DS Tuc A b | 11 / 25 | 80.34 | 60.14 | 137.97 | 43.39 |

These are the original campaign scores. The last three columns are diagnostics. They reuse observations, sometimes with different subsets or priors, so adding their scores would overstate the evidence. The follow-up tests below explain why even a row of large positive values deserves scrutiny.

## What changed when we inspected the light curves

### Kepler-90 h and Kepler-89 e — fitting the clock

With three transit times for Kepler-90 h, fitting a period and a reference time leaves just one independent timing deviation. Interactions with Kepler-90 g can explain it. The good-transit test also reused all three observations. In a targeted recheck, removing cosmic-ray flagged measurements and allowing each transit its own depth brought that score from 14.38 to 0.40.

Kepler-89 e exposed a different problem. Cosine detrending gave an extraordinary ln B of about 1,204 where the standard fit gave 34.76. One window lacked observations on both sides to anchor the trend. After enforcing that requirement and comparing the same observations across reductions, the cosine score fell to 58.20. The preference disappeared when both models could adjust transit times. See the [detrending and timing tests](reports/Transit%20robustness%20validation.md).

### Kepler-1657 b — a gap that looked like an early exit

In one transit the observations stopped for 22 hours just after the midpoint. The last three raw measurements were consistent with the planet still covering the star. Detrending lifted those points enough to suggest that the transit had ended early. Using raw flux for that event brought the flexible-timing score below zero in all five repeat fits. The first-look score had a median of 0.1 when we kept only complete transits.

### TESS — the strongest apparent shadow

TOI-1859 b lost its large first-look preference in the good-transit fit. HD 207897 b lost it when timing was flexible. Neither showed a separate shadow outside the planet's transit.

**DS Tuc A b was the only survivor that passed the outside-transit test.** It also had a crowding warning. Its star varies enough that the estimated brightness just outside transit was typically off by about 2,300 parts per million, over half the planet's transit depth.

We placed synthetic planet-only transits at other times in the same light curve. For three of the four scores, at least one moonless control scored higher than the real planet. The exception was the good-transit fit, where a few disturbed events carried much of the signal. In raw flux, a model allowing for starspot crossings explained the strongest features better than adding a moon alone. A smaller residual preference remained sensitive to how we modeled stellar noise. The small control samples and checks chosen after inspecting the signal leave its origin open.

## What the search can tell us

The other 13 survivors showed timing or duration variations without passing the Pandora photometric screen. Other planets and measurement errors can produce those variations. Our [timing reliability audit](reports/Timing%20reliability%20audit.md) illustrates the problem. TOI-1174 b passed a timing test on archived measurements, then failed when we refitted the transits and tested predictions against later data.

This was an exploratory search. Independent validation stopped early, and the targeted rechecks have not been applied uniformly across the archive. We cannot infer how common moons are, estimate a survey-wide false-positive rate or exclude moons around these planets.

The most useful next test is a prediction. Fit the proposed moon using some transits, then specify when and how deeply it should dim the star in observations held back from the fit. Compare that prediction with planet-only controls that include timing shifts, changing depths and stellar activity. That would give a promising signal a chance to fail on data that played no part in selecting it.
