# Timing reliability across TESS and Kepler

**No dynamical promotions. Keep this screen experimental.** **TOI-1174 b** was the only TESS target to pass both 5% tests in the archive. It failed the local refit and prediction checks. The audit also missed every injected TESS moon and flagged one reserved planet-only series. The four Kepler systems have strong timing signals, but the predictions and mass checks below give no convincing preference for a moon.

These results apply to the selected targets. They cannot establish moon occurrence or exclude moons. The archived TESS counts remain ten screening survivors, eight timing-only and two photometric. The photometric track was untouched.

## TESS

All 363 good archive events had controls from the same file. Each p-value is the fraction of resampled constant-planet series at least as extreme as observed, with a plus-one correction. The provisional screen requires timing and joint p both strictly below 0.05 in the primary mass-constrained search. Duration is reported separately. The last column gives later-transit flux χ² of the linear model minus that of the moon prediction. Positive values favor the moon prediction.

| Target | Events | Timing p | Duration p | Joint p | Flux gain |
|---|---:|---:|---:|---:|---:|
| HD 56414 b | 25 | 0.3020 | 0.4670 | 0.2240 | -40.1 |
| TOI-1174 b | 18 | 0.0055 | 0.0153 | 0.0319 | -77.8 |
| TOI-1437 b | 38 | 0.2010 | 0.2640 | 0.6060 | -48.2 |
| HIP 97166 b | 76 | 0.2770 | 0.7340 | 0.2640 | -27.7 |
| TOI-1184 b | 105 | 0.6660 | 0.9990 | 0.9530 | +2.0 |
| HD 86226 c | 30 | 0.2910 | 0.3480 | 0.3040 | -11.8 |
| TOI-283 b | 48 | 0.5270 | 0.9560 | 0.7420 | -20.3 |
| TOI-1751 b | 23 | 0.2300 | 0.3520 | 0.1490 | +4.5 |

### TOI-1174 b warrants follow-up as a timing anomaly

The first run gave joint p = .044. With 9,999 draws it gave .0319. The local refit of the same 18 transits gave timing p = .089 and joint p = .150. The search used the same 73 accepted calibration injections. Extra simulation draws reduce Monte Carlo error but add no new light curves.

| Mass cap | Period (hours) | Fitted mass fraction | Joint p | Full flux gain | Later flux gain by rank |
|---|---:|---:|---:|---:|---:|
| 50% | 29.17 | 50.0% | 0.0319 | -0.6 | -77.8 |
| 50% | 33.76 | 46.3% | 0.0325 | +0.4 | -86.1 |
| 50% | 40.05 | 41.3% | 0.0345 | +2.0 | -75.3 |
| 25% | 40.34 | 25.0% | 0.0106 | -2.1 | -39.9 |
| 10% | 40.33 | 10.0% | 0.0045 | +3.8 | -16.0 |
| 5% | 40.33 | 5.0% | 0.0037 | +1.5 | -8.0 |

The primary optimum hits the equal-mass boundary. The 33.76 and 40.05 hour solutions fit nearly as well. The smaller caps move the optimum toward 40.33 hours. Each cap has its own control distribution, so a smaller p-value can accompany a worse fit. Only the 50% cap sets the screening label. The smaller caps are exploratory sensitivity checks, with no adjustment for comparing caps or targets.

Full flux gains compare each specific fitted orbit with the linear baseline on all 18 events. Later flux gains evaluate the same rank and cap reselected on the first 11 events. The selected period can change. All 20 rank and cap combinations lost to the linear model on the last seven events. See [retained solutions](../research_notes/timing_audit/TOI-1174.01/solutions.csv) and [control comparisons](../research_notes/timing_audit/TOI-1174.01/peaks.csv).

## Keplerive's measurements for those identifiers. The corrected Kepler survivor list contains no timing-channel entries. The four are historical follow-up targets. All 40 epochs were matched. Both the archive and local refits reach the Monte Carlo floor of .001 for timing and joint gain in each system. A large timing variation alone can produce a large joint gain.

| Target | Later events | Moon flux gain | Timing sinusoid flux gain | Assessment |
|---|---:|---:|---:|---|
| KOI-1772.01 | 4 | +466.1 | +464.2 | The leading fit hits the 50% boundary. Its later flux gain over the sinusoid is only 1.9. Lower-mass alternatives remain available. |
| KOI-868.01 | 1 | −6710.4 | −6647.8 | Both predictions fail on the single later event. |
| KOI-2691.01 | 5 | +11.7 | +59.3 | The timing-only sinusoid predicts later flux better. |
| KOI-1103.01 | 5 | −84.5 | −84.2 | Both predictions lose to the linear fit. |

A timing sinusoid is a simple proxy for a periodic planetary perturbation. This comparison does not identify a perturber. Mass fractions assume circular speed, the catalog planet mass as the system total and a projected edge-on wobble. Full N-body fits, tidal evolution and RV constraints are outside this audit.

## Sensitivity check

Each target has a separate reserved planet-only series and two Pandora injections with radii of one and two Earth radii at 0.35 Hill radii. They share noise windows, with distinct randomized geometries for the two moons. The existing moon_factor adds occultations and barycentric wobble using its mass–radius relation and mass cap. The fitter can reject different events in each series. Counts below are threshold crossings, without requiring recovery of the true orbital period.

| Mission | Planet-only | One Earth radius | Two Earth radii |
|---|---:|---:|---:|
| TESS | 1/8 | 0/8 | 0/8 |
| Kepler | 0/4 | 3/4 | 4/4 |

The HD 86226 c reserved planet-only series crossed both thresholds. Two of its fitted offsets exceed seven uncalibrated timing errors. The actual target did not trigger. The Kepler trigger frequencies also exhibit substantial aliasing. With one realization per size and target, these are sensitivity checks only. A deployment decision needs independent, repeated injections across phases, separations, masses and noise levels, including the upstream selection and detrending. Do not treat the empirical cut as a validated veto.

## Measurement and scoring

1. Use the archived global geometry and catalog of good epochs. Locally normalize PDCSAP windows and refit the baseline, depth, time and stretch using the repository transit fitter. Use quality zero, with the survey SPOC mask when strict quality removes an entire event (TOI-283 b epoch −37). The local replay bypasses upstream survey detrending and uses one noise scale per target, including mixed cadences.
2. Tile each file with disjoint windows outside all predicted target transits. Reserve one available window per epoch for sensitivity tests, then fit constant transits in other windows. The fitter accepted 1,975/2,427 TESS and 439/468 Kepler calibration injections. Sample without replacement within each file per series, keeping paired errors and offsets together. Reuse across 999 draws (9,999 for the TOI-1174 b archive) means these draws have limited independent information.
3. Refit a timing line and constant duration. Search the joint gain of a circular wobble from the nominal 0.4895 Hill boundary to 25 cycles per planetary orbit. Exclude orbits inside the archive's approximate Roche limit of 2.5 planet radii. Evaluate the mean and difference of the two contact shifts. Fit the wobble coefficients subject to a disk constraint on amplitude at every frequency. Refit nuisance parameters at the boundary. The radius is the satellite fraction cap times the orbital separation divided by circular transit speed, using the catalog mass as total mass. A 50% boundary corresponds to an equal-mass pair. These bounds do not guarantee long-term stability. Repeat the constrained frequency search for every control series at every cap. Retain up to five local maxima per cap, including aliases. For each peak compare its gain against the maximum over all frequencies in each control at that cap. The joint test uses the linear baseline. Separately report gains over a timing-only sinusoid. Grid spacing is one eighth of the inverse epoch span with a half-bin offset. These are within-target tests conditional on accepted events, with no survey multiplicity correction.
4. Save joint profile grids with free depth and linear baseline, plus fixed-duration timing estimates. The scan uses the fitted estimates and calibrated diagonal weights. Resampling preserves within-event associations but cannot model cross-event noise. Profile grids are diagnostics and the fixed-duration slice is a coarse estimate.
5. Train a linear baseline, a timing sinusoid and a moon model on the first 65% of epochs rounded down, with at least five training events. Evaluate later flux at predicted timing and stretch, refitting only depth and local baseline. The global geometry and original epoch selection use the full data. This retrospective comparison is not independent confirmation.

## Reproduction

From the repository root with the archived validation worktree, historical Kepler catalog, environment and local FITS files available, run

```sh
for mission in tess kepler
do
  .venv/bin/python -m exomoons.timing_audit --mission "$mission"
  .venv/bin/python -m exomoons.timing_audit --mission "$mission" --score
  if [ "$mission" = tess ]
  then
    .venv/bin/python -m exomoons.timing_audit --score --pid TOI-1174.01 --archive-draws 9999
  fi
  .venv/bin/python -m exomoons.timing_audit --mission "$mission" --followup
  .venv/bin/python -m exomoons.timing_audit --mission "$mission" --summary
done
```

Use --pid for individual targets in the first three steps. Use a fresh --output directory when changing the input archive or injection settings. The summary combines existing files for the full selected mission. The archive and raw light curves remain unchanged.

[TESS results](../research_notes/timing_audit/tess_timing.csv) · [Kepler results](../research_notes/timing_audit/kepler_timing.csv) · [TESS injections](../research_notes/timing_audit/tess_injections.csv) · [Kepler injections](../research_notes/timing_audit/kepler_injections.csv)

Each [target folder](../research_notes/timing_audit/) contains fits, injection parameters, scores, joint grids, predicted flux losses and follow-up statistics. The peaks.csv file covers all sample types. The solutions.csv file records the archive peaks with their mass fractions, full-data comparisons and independently selected early frequencies. The older TOI-1174 b aliases.csv is a separate exploratory frequency refinement. The audit uses the same discrete grid for observations and controls. In fits.csv the label null denotes a calibration injection. Read it with pandas keep_default_na=False and na_values=[""] to preserve that label. Tc is relative to the window center in days. The dt and dur columns are in minutes.
