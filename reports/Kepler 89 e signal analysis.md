# KOI-94.03 (Kepler-89 e) — a cosine artifact and a timing-sensitive signal

**Keep the V2 pass in the screening record. Leave this target off a high-confidence exomoon shortlist.** I reproduced the cosine result and traced its extreme value to an artificial deepening of a single transit. Changing only that transit’s baseline brings ln B from 1,204.27 to 62.52 and restores the jackknife pass. The substantial remaining preference deserves a different investigation. The standard best fit gets almost all its improvement without any visible moon. After V2 alignment, most of the gain comes from three incompletely covered events where a common timing shift works at least as well locally.

[Full screening record](../research_notes/KOI-94.03/screening.json) · [Cadence data, refits and scripts](../research_notes/KOI-94.03/)

![Q12 detrending comparison and contributions by epoch](../research_notes/KOI-94.03/diagnostics.png)

## Why the classification changed

The paired campaign records one V1 rejection for detrending or seed robustness. Cosine is the only failed vote among those variants. Both versions flag the momentum dump as a caution. [V2 recomputes shared votes](../src/exomoons/vet.py#L786) from finite ln B ≥ 3 and retains the original vote in the saved measurements. The consistency checks on the first look and V2 alignment do not test the cosine fit itself. Substituting only the cosine vote suffices to remove the recorded V1 rejection here. The historical 1,579.71 result also has a false candidate vote, but its saved summary alone cannot localize the cause.

| Campaign comparison | ln B | Interpretation |
|---|---:|---|
| First look, seeds 2 and 3 | 34.76, 33.50, 33.89 | Repeatable preference on the same data |
| Delete epoch +7, then +7 and +6 | 24.94, 8.22 | Refits survive removing both Q13 events |
| Three and six duration windows, SAP | 44.32, 13.30, 48.96 | All pass with appreciable sensitivity to preparation |
| Free depth, Gaussian process | 32.13, 71.27 | Survives these noise and depth alternatives |
| Cosine | 1,204.27 | Fails the fixed-fit jackknife |
| Legacy alignment, then delete its strongest | 7.50, 2.865 | Drop-one median passes 2.8 by 0.065 |
| V2 alignment | 29.37 | Passes evidence and consistency |
| Outside the planet transit | −0.207 | Diagnostic only, no clear preference |

The legacy aligned deletion repeats were 1.452, 2.631, 2.865, 3.734 and 4.615. Three exceed 2.8 and two exceed 3. The median run’s own jackknife is false. The deletion rule uses the median evidence. Repeats measure sampler variability. The variants share observations and many model assumptions, so their Bayes factors cannot be multiplied as independent confirmations.

## Q12 — how the filter creates the extreme result

Epoch +5 is centered at BKJD 1139.0000. The cleaned light curve is continuous nearby. The [other-planet masks](../src/exomoons/search.py#L480) leave a gap from −25.31 to −2.75 hours. The fitted centers of KOI-94.01, .04 and .02 precede this transit by 19.79, 11.22 and 7.63 hours. Their exclusion windows overlap. Pandora splits the robust cosine detrending at gaps longer than 12 hours and masks the central 8.74 hours from baseline fitting. The new segment therefore starts **inside the masked transit**. Its early trend relies on extrapolation.

At BKJD 1138.885398, the first point after the gap, the standard depth is 1,909 ppm. Relative to the local +6 to +16 hour median, quality-zero corrected and aperture flux give depths of 1,919 and 2,026 ppm. The cosine reduction gives **5,213 ppm**. Across every other epoch the maximum absolute standard–cosine difference is under 97 ppm. The effective per-point errors also change from 117.0 to 86.6 ppm. This amplifies discrepancies.

I reran the cosine filter with a 26.4-hour break tolerance and substituted only the 33 Q12 window points, preserving every original cosine uncertainty, timestamp, prior and other flux value. The first trend value changes from 1.003728 to 1.000404 and the depth returns to 1,908 ppm. Bridging a gap is an exploratory control, not a recommendation to bridge arbitrary spacecraft interruptions. [Trend comparison](../research_notes/KOI-94.03/gap.csv) · [Local photometry](../research_notes/KOI-94.03/raw12.csv)

| Cosine refit | ln B | Fixed-fit Δχ² left after top epoch | Best period | Best moon radius / stellar radius |
|---|---:|---:|---:|---:|
| [Original](../research_notes/KOI-94.03/cosine.json) | 1,204.27 | −106.71 | 8.835 d | 0.03035 |
| [Q12 baseline changed](../research_notes/KOI-94.03/bridged.json) | 62.52 | 113.99 | 3.603 d | 0.00212 |
| [Q12 excluded](../research_notes/KOI-94.03/cosine_omit_12.json) | 58.20 | 105.58 | 6.088 d | 0.00111 |

The original pair improves χ² by 2,628.44 in Q12 against 2,521.74 overall. The first two points alone supply 1,268. Its moon radius presses against the 0.03036 ceiling and the pair still has χ² per point of 5.70. The fixed-fit jackknife requires 18 after removing the strongest epoch. Refitting allows a very different solution to emerge, explaining why a failed jackknife can coexist with strong deletion evidence. These χ² contributions describe fitted curves and cannot be apportioned as fractions of ln B.

As a control, [removing Q12 from the standard fit](../research_notes/KOI-94.03/standard_omit_12.json) changes ln B only from 34.76 to 34.59. On the 33 omitted standard points the refitted pair has χ² 25.59. On the original cosine version of those points the corresponding cosine refit has χ² 5,131.23. Both preparation and weights differ.

## Standard fit — a timing signal survives

[At the campaign best fits](../research_notes/KOI-94.03/standard.csv) the planet-plus-moon model improves χ² by 92.705. I kept its masses, orbit, planet and stellar parameters fixed and shrank only the moon radius to effectively zero. This costs **0.136** in χ². The maximum extra occultation is 4.67 ppm. The fitted moon would have 4.32 Earth masses in about 0.34 Earth radii, using its own fitted stellar radius. This extreme combination illustrates how independent size and mass priors can reward motion of the planet. It is a single optimum, not a physical measurement.

Shifting the planet-only template separately in each of 11 transit windows, with no shape changes, gains [96.40 in χ²](../research_notes/KOI-94.03/standard_profile.csv). This flexible fit pays no complexity penalty here. It shows what structure the pair can fit. It does not establish a Bayes factor for a timing model. The two Q13 offsets are −9.6 and −9.9 minutes relative to the planet-only optimum.

The dump at epoch +7 occurs 34.9 minutes before predicted center. The [quality mask](../src/exomoons/lc.py#L14) excludes its cadence. The remaining points within one hour of the dump contribute just 0.38 of that window’s 22.93 Δχ². Epoch +6 supplies another 22.42. Together with the ordinary deletion refits, this weakens a localized dump explanation. Longer instrumental effects remain possible. The wing centroid and background diagnostics stay below 2 in absolute z.

## V2 alignment — where the evidence moves

Only five epochs pass timing quality cuts. V2 fits a quadratic to those five and estimates zero residual timing variance after shrinkage. [It also shifts the poorly constrained events](../src/exomoons/gauntlet2.py#L531), which legacy alignment leaves alone. The sole earlier good epoch is −8, followed by +6, +7, +12 and +13. The quadratic interpolates across a 14-orbit gap with no good timing measurements. The first observation at −13 is an extrapolation. [Timing table](../research_notes/KOI-94.03/timing.csv)

| Epoch | V2 timing correction used, min | Coverage issue | V2 Δχ² | Best extra planet delay, min |
|---|---:|---|---:|---:|
| −2, Q8 | −7.26 | Almost no immediate pre-transit baseline | 39.90 | +13.7 |
| −1, Q9 | −8.24 | Missing ingress | 20.82 | +13.9 |
| 0, Q9 | −8.95 | Missing egress | 29.56 | +16.3 |

These three windows supply **90.28 of 121.00** net Δχ². A single common delay of **14.5 minutes** applied to the aligned planet-only model in these windows gains **97.08** there. This is a post hoc local comparison. All other windows are unchanged. Across the entire fit, 116.62 of 121.00 comes from 3.2–4.9 hours either side of the original predicted centers, around ingress and egress. The separate legacy wing test excludes exposures reaching within 0.6 transit durations of center and gives near-neutral evidence. It cannot rule out overlapping transits.

The [aligned solution](../research_notes/KOI-94.03/aligned.json) has a 4.546-day period, a moon radius of 0.02716 stellar radii and a planet radius of 0.03121. Their combined area corresponds to a single radius of 0.04137 if the disks do not overlap. The model splits much of the main transit between two disks. Here reducing the moon radius alone removes a large part of the main eclipse. The appropriate comparison is with a refitted planet. The aligned consistency test passes because outside epoch −2 the model expects 78.52 and obtains 81.10. A coherent timing error can also pass that check.


## Sensitivity to incomplete events

I repeated the V2 light-moon fit holding the upstream planet fit, detrending, errors and alignment training data fixed. The first comparison keeps every flux point and changes which windows receive V2 alignment. The others remove observations from the likelihood for both hypotheses. These exploratory choices were made after seeing the campaign results.

| Fit | ln B | Implication |
|---|---:|---|
| All windows, campaign V2 | 29.37 | Reproduced to numerical precision |
| [Apply V2 shifts only to five good epochs](../research_notes/KOI-94.03/hybrid.json) | 6.73 | Much smaller preference survives with identical photometry |
| [Fit only those five epochs](../research_notes/KOI-94.03/good_only.json) | 0.73 | Five repeats span 0.20–1.77, all below 3 |
| [Exclude Q8 only](../research_notes/KOI-94.03/aligned_omit_8.json) | 17.73 | Strong preference survives removing the top aligned epoch |
| [Exclude Q8 and Q9](../research_notes/KOI-94.03/aligned_omit_8_9.json) | 3.15 | Five repeats span 1.78–3.39, three above 3 |

**The strongest counterargument is that the fit without Q8 predicts Q8 well.** With Q9 retained, the pair beats the planet by 49.22 in χ² when evaluated on Q8. Removing both quarters changes the result. The refitted pair then loses 30.02 in χ² on the three omitted events combined. The best periods are 3.205 and 9.795 days respectively, compared with 4.546 days in the full fit. This suggests shared structure across adjacent events with little support for a unique satellite orbit. These are [frozen best-fit predictions](../research_notes/KOI-94.03/predictions.csv) conditional on shared preprocessing. They do not integrate over posterior uncertainty.

The five-epoch result loses statistical power and uses the events that trained the alignment. It cannot by itself disprove a moon. The comparison with identical fluxes is especially informative because it isolates the effect of applying the fitted timing curve to uncertain windows. The hybrid optimum moves to a 2.17-day period.

## How similar are the fitted curves to a shifted planet?

I [matched the planet-only curve to the pair curve](../research_notes/KOI-94.03/shape.py) by shifting it independently in each epoch over ±30 minutes in 0.1-minute steps. This comparison uses model fluxes and observational weights. It never fits those shifts to the noisy data. The percentage is the reduction in summed squared distance between the curves, weighted by inverse variance. It describes their shape, not the fraction of evidence due to timing.

| Best-fit curves | Distance removed by timing shifts | Maximum extra moon occultation |
|---|---:|---:|
| [Standard](../research_notes/KOI-94.03/standard_shape.csv) | 98.0% | 4.7 ppm |
| [Cosine with Q12 baseline changed](../research_notes/KOI-94.03/bridged_shape.csv) | 95.6% | 5.4 ppm |
| [Cosine without Q12](../research_notes/KOI-94.03/cosine_omit_12_shape.csv) | 93.1% | 1.5 ppm |
| [V2 aligned](../research_notes/KOI-94.03/aligned_shape.csv) | 90.3% | 870 ppm |

Even the large aligned disk mainly reshapes the combined transit to resemble a shifted planet. In Q8–Q9 the fitted pair itself mimics delays of 13.5, 13.7 and 12.9 minutes. A moon can produce timing variations, but this test identifies no unique cause.

## What would change the assessment?

The campaign reports calibrated timing p = 0.00182, rising to 0.922 in its timing jackknife. Duration variations have calibrated p = 0.908. Timing is a credible alternative in this specific system. [Jontof-Hutter, Dalba & Livingston (2022), Table 8](https://arxiv.org/pdf/2207.08917#page=15) explored two possible additional planetary perturbers and obtained substantially improved timing fits for both. Those models do not settle the origin of the residuals here.

The next discriminating test is a common fit of the known planets, with uncertainty in transit times and local baselines carried through both hypotheses. Include overlapping events explicitly, require physically plausible satellite mass and radius combinations, and test predictions for excluded transits before using those epochs to tune alignment. Promote the candidate if one physical satellite solution predicts repeatable flux structure beyond a timing-flexible planet model.

For screening, I would mark this cosine result as compromised and require a gap-aware rerun before counting it. A large evidence value paired with a negative leave-one-out gain and a radius at its ceiling is a useful trigger for inspection. This case alone does not calibrate a new population-wide veto. No campaign rules or scores were changed.

[Reproduction instructions](../research_notes/KOI-94.03/README.md) · [Numerical checks](../research_notes/KOI-94.03/verify.py)
