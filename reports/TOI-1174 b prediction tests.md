# TOI-1174 b prediction tests

**Keep the linear ephemeris for prediction.** The moon search under the 25% satellite mass cap lost to the linear fit in all nine leave-one-sector-out comparisons. The two independent ground visits were inconclusive. The [5% archive screening trigger](Timing%20reliability%20audit.md) remains an exploratory timing anomaly.

## Frozen comparison

Before inspecting the ground flux, I fixed the 40.3362524-hour solution because it had the largest previously reported conditional gain. The 10% and 5% solutions use 40.3312717 hours. The [model specification](../research_notes/TOI-1174_prediction/protocol.json) and [midpoint and duration forecasts](../research_notes/TOI-1174_prediction/locked_predictions.csv) use all 18 accepted TESS transits. The forecasts include a separately fitted linear ephemeris and a timing-only sinusoid. They assume the selected periods remain coherent. They are point predictions without uncertainty intervals.

The [MAST query results](../research_notes/TOI-1174_prediction/mast.json) for TIC 154089169 contain only the ten individual TESS sectors already in the archive. Multi-sector validation files and alternate reductions duplicate observations. No new TESS epoch was available for a prospective comparison.

## Retrospective TESS tests

The table gives linear minus alternative flux χ². Positive values favor the alternative. The comparison uses the same local baseline and depth fit for each prediction. In the first four rows the training events determine the frequency, phase, amplitude and ephemeris. The original archive shape and quality selection are shared, so the results remain retrospective. The rows overlap and should never be summed.

| Test | Events scored | 25% cap | 10% cap | 5% cap |
|---|---:|---:|---:|---:|
| Train on first 11, predict last seven | 7 | −39.92 | −16.01 | −7.98 |
| Train on earlier sectors, predict next sector | 12 | −18.64 | −1.60 | +0.87 |
| Leave each sector out in turn | 18 | −29.81 | −7.42 | −1.86 |
| Predict one event ahead starting after six | 12 | −3.20 | +3.80 | +3.92 |
| Select period on all 18, fit other parameters on first 11 | 7 | +24.56 | +8.67 | +4.54 |
| Frozen forecast on six previously excluded events | 6 | +4.39 | +2.66 | +1.69 |

The 25% search beat the linear ephemeris on seven of 12 individual next-event predictions, but its losses outweighed its gains. It won only one of six forward sector comparisons. Sector 49 contains no accepted event. The excluded-event check is weak because the six events failed the original quality cuts and contributed to upstream processing. The timing sinusoid gained a similar +4.14 there.

## Independent observations

The [ExoFOP observing log](https://exofop.ipac.caltech.edu/tess/target.php?id=154089169) lists two LCO McDonald i-band visits outside the TESS sample. The frozen primary forecasts were 9.05 and 9.07 minutes later than the linear predictions. I compared the published relative flux with the TESS shape integrated over 15 seconds, allowing a nonnegative depth and a baseline linear in time or airmass. A Student-t sensitivity check used four degrees of freedom. Neither visit established a reliable preference.

- [14 April 2022, epoch 28](https://exofop.ipac.caltech.edu/tess/get_file.php?id=857142) had 479 exposures. Both fits reached zero depth. The [observer notes](https://exofop.ipac.caltech.edu/tess/get_file.php?id=866992) describe poor conditions and a nearby star in the aperture.
- [11 May 2022, epoch 31](https://exofop.ipac.caltech.edu/tess/get_file.php?id=866991) had 232 exposures. A time baseline favored linear by 11.29 in weighted χ² and 7.89 in robust loss. An airmass baseline gave zero fitted depth for both predictions. The visit ends before the primary forecast's final contact. The observers reported an ingress detection with their own reduction. This comparison uses frozen timings and does not refit that event's midpoint.

## Future check

The [forecast table](../research_notes/TOI-1174_prediction/forecast.csv) gives calendar times in barycentric TDB, requiring conversion for an observatory. Epochs 222 and 225 on 15 January and 11 February 2027 separate the linear and primary forecasts by about 18 minutes. No observation is scheduled here. Evaluate all qualifying new transits under the frozen rule, including those with smaller forecast differences.

## Reproduction

From the repository root, run the three scripts with the project environment. The first verifies the existing forecast against the original archive. The second uses local TESS files and the third downloads the two public LCO tables if absent.

```sh
.venv/bin/python research_notes/TOI-1174_prediction/freeze.py
.venv/bin/python research_notes/TOI-1174_prediction/validation.py
.venv/bin/python research_notes/TOI-1174_prediction/ground.py
```

[Event-level checks](../research_notes/TOI-1174_prediction/validation.csv) · [Ground comparisons](../research_notes/TOI-1174_prediction/ground.csv)
