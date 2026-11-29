# Exomoon search in TESS data

Targeted search for exomoon signatures around known transiting planets and planet candidates. Two runs,
chosen with the environment variable `EXOMOONS_RUN`:

| Run | Sectors | Results | Manifest |
|---|---|---|---|
| `recent` (default) | 96-108, the latest public year (roughly Sep 2025 - Aug 2026) | `results/` | `data/manifest.csv` |
| `all` | 1-108, the full archive | `results_all/` | `data/manifest_all.csv` |
| `kepler` | Kepler quarters 0-17 (May 2009 - May 2013), long cadence | `results_kepler/` | `data/manifest_kepler.csv` |

Example: `EXOMOONS_RUN=all uv run exomoons search`. For the full archive, `search.run_streaming()` searches
stars while the download is still running; `search.merge_waves()` then writes `search_results.csv`.

**Kepler run** (`src/exomoons/kepler.py`): `EXOMOONS_RUN=kepler uv run python -m exomoons.kepler catalog` builds the
planet list from the NASA Exoplanet Archive's cumulative KOI table (CONFIRMED and CANDIDATE) plus confirmed Kepler
planets that are not KOIs (Kepler-1708 b, whose epoch the archive lacks, is set from its two transits), and two
samples: `giants` (Kipping et al. 2022's cool-giant cuts: 0.5-2 Jupiter radii and insolation < 1, Teq < 300 K or
P > 400 d, plus the benchmark systems Kepler-1625 b, Kepler-1708 b, Kepler-1513 b and Kepler-150 f) and `p10`
(every planet with P >= 10 d). `... kepler download giants|p10 [threads]` fetches the long-cadence PDCSAP light
curves from MAST's per-star directories. Star ids in the `tic` columns are KIC numbers; times are converted to the
pipeline's BTJD frame (negative for Kepler); the `sector` column holds the quarter. Two transits suffice to be
searched (`min_transits=2`), but the refits without the strongest transits need three or more.

## Pipeline

Run the stages in order with `uv run exomoons <stage>`:

| Stage | What it does | Output |
|---|---|---|
| `catalog` | Merges ExoFOP TOIs (false positives removed) with NASA Exoplanet Archive confirmed transiting planets | `results/planets.csv`, `results/targets.csv` |
| `download` | SPOC 2-min light curves for the target stars (URLs parsed from MAST's bulk scripts); TESS-SPOC, else QLP, full-frame-image light curves where no 2-min data exist; resumable | `data/raw/sXXXX/`, `data/manifest.csv` |
| `search` | Per planet: ephemeris refit on our data, Pandora detrending, per-transit timing/duration/depth fits, stacked moon-wing test with control stacks, Pandora planet+moon vs planet-only Bayes factor | `results/search_results.csv`, `results/search/<planet>/` |
| `rank` | Population calibration of timing errors, signal selection, vetting (quick checks: centroid, background, momentum dumps, physical limits, companions, dilution, transit depths no moon explains; then Pandora reruns with other detrending windows and seeds, without the strongest transits, and with a massless moon on transits aligned to the linear ephemeris, run as separate jobs and stopped once one rejects the signal) | `results/candidates.csv` |
| `inject` | Injection-recovery of synthetic moons into real light curves, rerunning the whole search | `results/injections.csv` |
| `report` | Figures | `results/figures/` |

Code lives in `src/exomoons/`; downloaded data in `data/` (never modified after download).

## Methods in brief

- **Light curves**: SPOC PDCSAP flux (2-min) with lightkurve's default quality mask; TESS-SPOC or QLP
  full-frame-image flux (30 min in sectors 1-26, 10 min in 27-55, 200 s from 56) as fallback. Normalised
  per sector. Transit models and Pandora average over each exposure (5 sub-exposures for 10 min and longer).
- **One depth across data products** (`dilution.py`): the products correct for light from neighbouring
  stars differently, so a transit can be shallower in one product (early QLP sectors: often 0.4-0.5x the
  SPOC depth). Each (product, cadence) group whose depth differs from SPOC 2-min by more than 3 sigma and
  5 % is rescaled about the out-of-transit level (dropped if off by more than 3x) before the moon tests.
- **Detrending**: Pandora's `prepare_lightcurve` (wotan biweight, window 4 x T14, transit masked; noise
  with a red-noise factor beta). Other planets' transits are removed first.
- **TTV / TDV**: each transit is fitted with the global transit shape (shift, stretch, depth, local
  line). Errors are the larger of the curvature error and the profile-likelihood width over the full
  search range. Chi-square tests against a linear ephemeris / constant duration, with errors
  calibrated on the population of single-planet systems and a leave-one-out check.
- **Stacking test (orbital sampling effect)**: the flux around the planet's transits is stacked in the
  planet's frame and fitted with the average moon-dip profile (arcsine-distributed moon positions)
  for moon distances up to 0.49 Hill radii. The null distribution comes from the same light curve
  stacked at transit-free times.
- **Photodynamical test**: Pandora 2.1 `detect` (planet+moon vs planet-only Bayes factor with an epoch
  jackknife; candidate at ln B > 3 with the jackknife passed), then Pandora's full `NestedSampler` for
  candidates that survive vetting.
- **Moon-specific evidence** (vetting, added in the full-archive run): Pandora's moon may weigh up to half
  the planet whatever its radius, so changes in the planet's own transit times or shape can earn a large
  Bayes factor with an impossibly dense moon (HD 332231 b: 25 Earth masses inside 1 Earth radius). A
  Pandora signal must therefore also hold with a massless moon on the light curve with every transit
  moved onto the linear ephemeris (shifted by its O-C, in-transit part scaled to the template duration),
  including without its strongest transit. On 12 injected moons that the search had recovered, this
  test kept 9; the three it lost were found mainly through the planet's wobble (aligned ln B <= 4.7).
- **Kepler additions** (vetting): two more Pandora reruns after Kipping et al. (2022), who required a moon signal to
  survive several detrending algorithms on both SAP and PDC flux: a robust cosine filter (`cosine`) and the
  biweight on the simple-aperture flux (`sap`). The **simultaneous-GP rerun** (`gp`): Pandora's own GP noise model
  fitted with the transit on the light curve that was not detrended first (a review of Pandora showed that its
  default detrending gives false moon candidates on variable stars; `pandora_review/`); it keeps all injected moons
  of 2-6 Earth radii. The **outside-the-transit test** (`wing`): the aligned massless-moon test on the points more
  than 0.6 T14 from each aligned mid-transit, so that only the moon's own transits beside the planet's give
  evidence; it keeps 57 % of recovered injected moons, so it ranks (`strong` in candidates.csv) but does not
  reject. In the Kepler run every Pandora signal gets every rerun (`rank.vet_all(rerun_all=True)`).
- **Fit windows with the star's own mass** (`search.prep_kw_for`): Pandora 2.1 sizes the moon zone for a
  solar-mass star; the pipeline passes windows computed with the catalog mass (26 % wider at 0.5 M_sun).
- **Per-star false alarms** (`scripts/planet_only_fpr.py`, after Heller & Hippke 2024): the planet's own transit,
  without a moon, placed at other times of the real light curve; run on the signals that pass every rejecting test.
- **Stacked timing** (`vet.stack_timing`) is recorded as a diagnostic only: on Kepler control planets it flagged
  73 % at p < 0.01, so it cannot separate timing variations from noise in shallow stacks.
- Scripts of the Kepler study (search, ranking, injections, false alarms, figures) are in `scripts/`; the write-up
  is `results_kepler/SUMMARY.md`.
- **Depths no moon explains** (vetting, added in the full-archive run): a moon can deepen a transit by at
  most ~49% (radius <= 0.7 planet radii) but cannot remove it, and its extra depth changes from transit to
  transit. Flagged: covered epochs shallower than (deeper half) / 1.49 at > 5 sigma, including epochs the
  per-transit fits drop for lacking a 5-sigma depth; and depth steps between sectors (> 5 sigma) while
  the transits within each sector agree (aperture or contamination changes).
