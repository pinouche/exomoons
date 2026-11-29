# Exomoon search in one year of TESS data (sectors 96-108)

## Result

**No exomoon candidates.** I searched 1,851 known transiting planets and planet candidates. 186 of
them triggered at least one of four tests. Every one of the 186 traces back to something that is not a
moon: an eclipsing binary, one bad transit, a planet too close to its star to keep a moon, or a signal
larger than any moon could make.

This null result is expected. One year of TESS data covers most of these stars for only about two
sectors, so a planet with P > 10 days shows only a handful of transits. Injected moons are found about
half the time at **~6 Earth radii**, rarely at 3-4, and essentially never at 1-2. The exception is the
best target, WASP-117 b, where moons down to 2-3 Earth radii are found two times out of three.

## Data

- **Window:** TESS sectors 96-108, the 13 most recent public sectors (about Sep 2025 to Aug 2026).
- **Targets:** 9,957 planets: ExoFOP TOIs without false positives, plus NASA Exoplanet Archive confirmed
  transiting planets. 2,439 of them, on 2,272 stars, have data in this window.
- **Light curves:** 4,747 files (10.5 GB). 4,426 are SPOC 2-min light curves. The other 321 are QLP
  full-frame-image light curves for stars without 2-min data. TESS-SPOC full-frame-image light curves are
  not yet released for these sectors, and QLP stops at sector 104.

## What was searched

| Step | Planets |
|---|---|
| Data in sectors 96-108 | 2,439 |
| Fully searched (at least 3 transits with data, transit SNR at least 7 in this data) | 1,851 |
| Pandora planet+moon vs planet-only test | 1,798 (53 others have no physical moon orbit) |
| Timing and duration tests (at least 3 well-measured transits) | 1,335 |
| Stacking test (stable moon zone reaches beyond ~1.5 Roche radii) | 592 |
| Signal in at least one test | 186 |
| **Survived vetting** | **0** |

Not searched: 295 with too low SNR, 183 with fewer than 3 transits, 75 whose transits fell in data
gaps, 27 with unusable data, 6 whose fitted duration disagrees with the catalog, and 2 duplicates.

The four tests:

1. **Pandora first look** (Pandora 2.1 `detect`). A nested-sampling Bayes factor of planet+moon against
   planet-only, plus Pandora's per-transit jackknife. The threshold is ln B > 3. This test also uses any
   transit timing and duration changes the moon would cause.
2. **TTV**: each transit's mid-time against a constant period.
3. **TDV**: each transit's duration against the average.
4. **Stacking**: the flux around all transits is added up in the planet's frame and searched for the
   average moon dip (the orbital sampling effect). It is calibrated against the same star's light curve
   at times with no transits. The stacking z-scores follow N(0,1); see `figures/null_distributions.png`.

Timing errors were calibrated on 964 single-planet systems. That inflated them by only ~10%.

## Why the 186 signals are not moons

A signal can fail more than one check.

| Test | Signals | Main reasons |
|---|---|---|
| Pandora | 74 | 52: host too close to its star for a moon to survive (the Hill-stable zone is about at the Roche limit). 43: Bayes factor drops below 3 without the strongest transit. 43: not robust to a different detrending window or sampler seed. 31: fit pinned at a prior edge, meaning the planet model itself fits badly. |
| TTV | 60 | 57: timing variations larger than any stable moon could cause (a moon can shift the planet by at most ~0.16 Hill radii). |
| TDV | 94 | 92: duration variations of 5-27% RMS (median 15%). A moon can cause at most ~2% for a typical one of these planets (0.4-8.5% across them). |
| Stacking | 6 | 6: the stacked dip is deeper than a moon smaller than the planet could make. |

Instructive cases (figures in `figures/`):

- **TOI-352.01**, ln B ≈ 20,700. The TOI notes say "previously retired as SB1 due to CHIRON RVs", i.e.
  a spectroscopic binary. Its grazing, V-shaped eclipse needs an impossibly heavy "moon" to fit.
- **TOI-941.01**, ln B ≈ 860. One transit is 2.5 times deeper and 1.8 times longer than the others (19σ
  off). Without it, ln B = -0.6.
- **TOI-709.01**, ln B ≈ 31. The transit is too long for a 0.15 solar-radius host, which suggests a
  blend or wrong stellar parameters. The fitted "moon" is 0.94 times the planet's size.
- **TOI-4296.03** and **TOI-249.01**: the stacking-test hits. The fitted dips are 2-3 times deeper than
  a moon smaller than the planet could make.

## Sensitivity (injection-recovery)

315 runs on 12 priority planets (at least 4 Earth radii, P at least 10 days, Tmag at most 12): one
no-moon control per planet and 303 injected moons. Each moon came from Pandora's planet+moon model and
was multiplied into the real light curve; then the whole pipeline ran unchanged. A test only counts as a
recovery on a planet where it stays silent in that planet's no-moon control. Recovery is measured at the
detection stage, before vetting.

| Moon radius (Earth radii) | 1 | 2 | 3 | 4 | 6 |
|---|---|---|---|---|---|
| Typical moon dip (ppm) | 56 | 226 | 450 | 800 | 2,033 |
| Recovered by any test | 0% | 3% | 9% | 9% | 44% |
| Recovered by Pandora | 0% | 0% | 5% | 8% | 42% |

Recovery depends strongly on the target. WASP-117 b (Tmag 9.6, 12 transits) recovers 67% of 2-3 Earth
radii moons and 100% of moons of at least 4. Most Tmag ≳ 11 targets with 4-6 transits catch only
6 Earth radii moons.

For scale, the disputed Kepler candidates are Kepler-1625 b-i (~4 Earth radii) and Kepler-1708 b-i
(~2.6 Earth radii). This TESS year would detect such moons only around its few best targets.

## Caveats

- **Targeted search.** Only known planets and TOIs were searched; there was no blind search.
- **Catalog ephemerides.** Some planets with inconsistent catalog periods, or large TTVs, were not found
  at their predicted times. That includes 34 bright, deep planets (Tmag < 12, depth > 1,500 ppm) such
  as TOI-1130 b and TOI-216. A blind period search around the catalog values would recover them.
- **Uneven pipeline versions.** Two fit improvements were applied only to the 356 stars that first
  failed: an impact-parameter bound and a wider ephemeris search. Planets that had already fit were not
  rerun.
- **Simplified orbit and star model.** Orbits are circular. Limb darkening comes from a Teff-based prior
  and is refit when the signal allows.
- **No full Pandora fits.** No signal survived vetting, so the slower full nested-sampling fits and the
  pixel-level check were not needed. The tools for both are in `src/exomoons/vet.py`
  (`full_fit`) and `src/exomoons/tpf.py`.
- **WASP-117 b recovery may be inflated.** Its no-moon control already has a large Bayes factor from one
  bad transit (ln B = 193, rejected by the jackknife).

## Files

- `results/search_results_ranked.csv`: every planet with every test statistic and signal flag.
- `results/candidates.csv`: the 186 planets with signals, vetting results, and why each was rejected.
- `results/injections_scored.csv`: injection-recovery results.
- `results/figures/`: sample, null distributions, injection-recovery, and diagnostic figures for
  selected rejected signals.
- `results/search/<planet>/`: per-planet fit summary, per-transit fits, and stacked profile.
- `README.md`: how to rerun the pipeline (`uv run exomoons <stage>`).
