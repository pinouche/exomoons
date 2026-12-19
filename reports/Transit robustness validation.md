# Kepler-89 e loses its moon preference when both fits allow timing variations

**Retain Kepler-89 e for timing analysis and keep it off the high-confidence moon list.** The original comparison gave ln B 34.76. Two independent fits that allow individual transit times to vary gave −0.52 and −0.82. The data provide no clear preference for adding a satellite under this timing model. A narrower timing prior also removes the original preference. These comparisons do not establish which physical process moved the transits.

The [revised pipeline](../research_notes/transit_robustness/pipeline.patch) is installed in an isolated build. The active validation campaign hashes the source in the main checkout, so its protocol, source and scores remain unchanged. All 56 tests passed, including comparisons of the timing likelihood against explicit time shifts in both models at two exposure resolutions. [Implementation and reproduction](../research_notes/transit_robustness/README.md)

## Real photometry

I checked the 16 exploratory targets in the preceding support audit. The safeguard excluded 395 window points across 12 targets from the cosine comparison. For all 16 targets I verified that the five matched reductions fed identical exposure times to the likelihood. This was a targeted check of data selection. I reran the evidence comparisons on Kepler-89 e only. [Kepler coverage](../research_notes/transit_robustness/support_kepler.csv) · [TESS coverage](../research_notes/transit_robustness/support_tess.csv)

For Kepler-89 e the cosine filter lacked a bracketing baseline in Q12. The matched fits omit all 33 points in that window. The same 470 observations remain in each reduction, covering ten epochs with in-transit data. The [matched results](../research_notes/transit_robustness/matched94.json) still show substantial differences.

| Reduction | ln B |
|---|---:|
| Standard | 34.59 |
| Three durations | 46.89 |
| Six durations | 11.62 |
| Cosine | 58.20 |
| Aperture photometry | 47.79 |

Matching cadences isolates the effect of using different reductions and uncertainty estimates. It leaves transit timing as a possible source of preference in every one of them.

| Separate diagnostic on standard photometry | ln B | Interpretation |
|---|---:|---|
| [V2 alignment, timing-quality subset](../research_notes/transit_robustness/good94.json) | 0.73 | Five events, 255 points. All five repeat estimates below 3 |
| [Independent delays within ±52.46 min, seed 1](../research_notes/transit_robustness/timing94_1.json) | −0.52 | Estimated sampling error 1.06 |
| [Same delay prior, seed 101](../research_notes/transit_robustness/timing94_101.json) | −0.82 | Estimated sampling error 1.04 |
| [Independent delays within ±15.74 min, seed 1](../research_notes/transit_robustness/timing94_narrow.json) | −3.20 | Sampling error 0.97, internal moon-run spread 2.66 |

The flexible comparison retains all standard windows, including partially measured events and a window with no central coverage. It integrates an independent timing offset for each of 12 windows under both hypotheses, alongside the global ephemeris and physical parameters. The bounds are exploratory choices of 10% and 3% of the measured duration. The narrow fit is sensitive to sampling. The consistent conclusion is loss of positive evidence, not a precise exclusion strength. The five-event comparison separately uses a light-moon prior and alignment trained on those events. It has less statistical power.

## Injection results

I used four seeds with a moon, a constant planet and a planet with variable transit times for each seed. The three cases share sampling, one exposed transit edge and noise within each seed. Each cell counts individual comparisons reaching ln B ≥ 3. These are diagnostic results, not full screening survival rates.

| Test | Moons recovered | Constant planet false positives | Timing-variable planet false positives |
|---|---:|---:|---:|
| Original cosine | 4/4 | 3/4 | 4/4 |
| Cosine with unsupported windows removed | 4/4 | 1/4 | 4/4 |
| Standard on the same retained observations | 3/4 | 1/4 | 4/4 |
| Timing-quality subset with alignment | 2/4 | 0/4 | 0/4 |
| Both models allow timing offsets | 4/4 | 0/4 | 0/4 |

The cosine safeguard removed a major source of spurious evidence. All four timing-variable controls still passed that test. The timing-flexible comparison separated the treatments in this pilot. Four realizations of one satellite configuration offer little precision for other systems. The [trial table](../research_notes/transit_robustness/pilot.csv) includes every result. The pilot used Pandora’s faster 0.90 preset and did not apply the full campaign’s near-threshold repeats.

## Sensitivity to lost coverage

A separate experiment used a known moon template, 100 control and 100 moon realizations per cadence, and a fixed score threshold of five. Each realization includes a gap at a transit edge. This checks how a weak known flux signal survives detrending. It bypasses orbit inference and cannot estimate the survey false-positive rate.

| Cadence | Control exceedances before → after | Moon recoveries before → after |
|---|---:|---:|
| [1,764 seconds](../research_notes/transit_robustness/stress_1764.csv) | 15 → 0 | 72 → 99 |
| [600 seconds](../research_notes/transit_robustness/stress_600.csv) | 23 → 0 | 66 → 62 |

The shorter-cadence setup loses four net recoveries. These experiments also differ in noise, so that trade-off cannot be attributed to cadence alone. Keep the timing-quality and flexible comparisons diagnostic. Before changing acceptance thresholds, measure recovery across independent stars, moon sizes, periods, real gaps and timing controls with a newly versioned validation run. Preserve the existing campaign as the comparison baseline.
