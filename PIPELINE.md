# Exomoon search in TESS and Kepler data

**Post-audit development version.** The reference results below were generated with earlier code.
Changes to the moon prior, evidence integration, exposure integration, timing limits and screening
require new fits, training-only recalibration and independent validation. Use a fresh
`EXOMOONS_RESULTS_DIR` with its own inputs and explicit manifest. Keep reference products separate.
See [repair status and targeted replays](audit/REPAIRS.md).

Targeted search for exomoon signatures around known transiting planets and planet candidates. Runs, chosen
with the environment variable `EXOMOONS_RUN`:

| Run | Sectors | Results | Manifest |
|---|---|---|---|
| `all2_rerun` (default) | 1-108, the full archive searched again from the raw light curves and screened end to end (the reference TESS result) | `results_all2_rerun/` | `results_all2_rerun/lightcurve_manifest.csv` |
| `recent` | 96-108, the latest public year (roughly Sep 2025 - Aug 2026) | `results/` | `data/manifest.csv` |
| `all` | 1-108, the full archive | `results_all/` | `data/manifest_all.csv` |
| `kepler` | Kepler quarters 0-17 (May 2009 - May 2013), long cadence | `results_kepler/` | `data/manifest_kepler.csv` |
| `kepler2` | Kepler, final run (the fixes below; `results_kepler/` kept as a record); the published record `kepler2_rerun` compares with | `results_kepler2/` | `data/manifest_kepler.csv` |
| `kepler2_rerun` | Kepler, searched again from the raw light curves and screened end to end (the reference Kepler result) | `results_kepler2_rerun/` | `data/manifest_kepler.csv` |
| `all2` | TESS full archive, final run (re-searched where the fixes matter, every signal screened again); the published record `all2_rerun` compares with | `results_all2/` | `data/manifest_all.csv` |
| `corot` | CoRoT long runs LRa01-LRa06 and LRc01-LRc08 (2007-2012), with the final runs' settings | `results_corot/` | `data/manifest_corot.csv` |
| `jwst` | JWST transit observations only: every public time-series visit holding a transit of a known planet (2022-2026) | `results_jwst/` | `data/manifest_jwst_run.csv` |

The final runs (`kepler2`, `all2`) use the per-transit point minimum of 8, the first-pass rule that keeps long runs
of cadences above the trend (`clip_run_max_s` in `config.py`), and the final screening rules. Write-ups:
`results_kepler2/SUMMARY.md` and `results_all2/SUMMARY.md`.

**Default TESS run** (`all2_rerun`, write-up `results_all2_rerun/SUMMARY.md`): the analysis as Codex performed it
on 2026-12-01 — every star searched again from its raw light curves with the December 1 code, then screened and tested
end to end, with `results_all2/` kept as the published record it is compared with. `all2`'s settings, plus two inputs
kept in the results directory, so no environment overrides are needed: the corrected manifest
`lightcurve_manifest.csv` (genuine single-sector light curves only; `data/manifest_all.csv` listed 818 multi-sector
validation products and 1 pixel file as sector coverage) and the free-depth prior `depth_prior_refit.json`, remeasured
on these light curves (`config.DEPTH_CALIBRATION`; `EXOMOONS_DEPTH_CALIBRATION` overrides it). For a fresh
replication, point `EXOMOONS_RESULTS_DIR` to a new directory; the manifest and prior then come from there. Steps:

1. `scripts/tess_lightcurve_manifest.py` writes the corrected manifest and `lightcurve_product_audit.csv`.
2. `uv run exomoons search WORKERS` searches every star (`search.run_all`); `tess_lightcurve_manifest.py refit
   WORKERS` refits the stars that gained photometry.
3. `scripts/depth_scatter.py remeasure depth_scatter_groups.csv WORKERS TARGETS.csv` (the calibration planets) and
   `scripts/depth_prior_range.py depth_scatter_groups.csv depth_prior_refit.json` calibrate the depth prior.
4. `scripts/tess_final_rescreen.py screen-base WORKERS`: ordinary screening, every rerun for every Pandora signal
   (`candidates_before_depth.csv`).
5. `scripts/tess_shortlist_followup.py WORKERS --refresh-coverage`: free-depth screening (`candidates.csv`),
   constant- and depth-matched planet-only controls paired at the same phases, the published moon injections replayed
   through the whole screening, prior-sensitivity refits, then `scripts/tess_shortlist_analysis.py` writes
   `SUMMARY.md`. The driver checks that every planned trial ran once and that the control pairs share their phase.

Method changes made with that run, now the code's behaviour in every run: wing and stack masks use each exposure's
own length (a long exposure centred outside the cut can hold ingress or egress); the leave-one-transit-out timing and
duration test removes the transit that lowers the refitted chi-square most (leverage-corrected) and stores the
statistic, so a probability that underflows to zero still calibrates; a screening retry reports the higher-budget
refit even when it lowers the evidence; the strongest-transit refits need two covered transits left; planet-only
controls recover their ephemeris from the synthetic light curve. Added after the run: near-threshold screening
decisions by the median of 5 seeds (`search.SEED_MEDIAN`; `EXOMOONS_SEED_MEDIAN=0` disables the near-threshold repeats).

**Reference Kepler run** (`EXOMOONS_RUN=kepler2_rerun`, write-up `results_kepler2_rerun/SUMMARY.md`): the same
procedure for Kepler, started by Codex on 2026-12-01, with `results_kepler2/` as the published record. `kepler2`'s data
and settings (Kepler's manifest has no product problem), plus the free-depth prior remeasured on these light curves,
`depth_prior_range.json` in the results directory. Steps: `scripts/kepler_search.py WORKERS` searches every star of
the published design (`survey_targets.csv`), then `scripts/kepler_shortlist_rerun.py WORKERS` retries incomplete
stars, screens (`tess_final_rescreen.py screen-base`), remeasures the quarter-depth prior on the published calibration
planets, runs the free-depth screening, the phase-paired constant- and depth-matched planet-only controls, the
prior-sensitivity refits, the published end-to-end and low-mass-giant injections and the first-pass cadence audit, and
writes `SUMMARY.md`. Set `EXOMOONS_RUN` for it: the default run stays the TESS one.

Example: `EXOMOONS_RUN=all uv run exomoons search`. For the full archive, `search.run_streaming()` searches
stars while the download is still running; `search.merge_waves()` then writes `search_results.csv`.

**Experimental v2 screening** is selected with `EXOMOONS_GAUNTLET=v2`. The reference TESS (`all2_rerun`) and
Kepler (`kepler2_rerun`) runs include versioned `v2/calibration_v2.json` and `v2/decisions_v2.json` files.
The `scripts/gauntlet_v2_*.py` drivers evaluate injections, calibrate thresholds, run controls, screen real
signals and compare the results. For a replication using `EXOMOONS_RESULTS_DIR`, copy both rule files from the
matching reference run into the new results directory's `v2/` subdirectory.

V2 requires both rule files by default. To bootstrap a new calibration or deliberately try the experimental
defaults, set `EXOMOONS_V2_ALLOW_DEFAULTS=1`. A missing calibration then uses the uncalibrated thresholds, including
a zero epoch probability cutoff, and a missing decisions file enables every test. Existing rule files still apply.
`EXOMOONS_V2_DECISIONS=0` explicitly enables every test while keeping the calibration requirement.

The 98% target is set by the percentiles fitted on development injections with ln B ≥ 3. A five-fold replay
refits both noise and thresholds outside each held-out set of KIC or TIC stars. It uses the recorded switches,
whose selection used the development data. The replay measured the following retention among testable injections.

| Statistic | Kepler | TESS |
|---|---:|---:|
| Rest-of-transits z | 241/247 (97.6%) | 111/117 (94.9%) |
| Season or sector consistency | 237/245 (96.7%) | 105/114 (92.1%) |
| Epoch consistency | 238/247 (96.4%) | 113/117 (96.6%) |
| Static bump | 242/249 (97.2%) | 119/122 (97.5%) |

The recorded configuration retains `aligned_s` as an explicit exception to the 5% moon-loss rule. It alone
rejected 7/131 (5.3%) of the screened Kepler development injections. The decision also considered the removal of
10/20 TESS transit-matched control false moons. `gauntlet_v2_validate.py replay` writes `v2/retention_replay.json`
with per-fold star IDs, pooled and equally weighted host retention, and coverage of the available screening records.

For prospective validation, select a reference run with `EXOMOONS_RUN` and execute the following from the repo root. The
selection records the trial list, development star IDs, calibration parameters and switches in `v2/holdout/protocol.json`
before injection outcomes are generated. Both stages use that snapshot. Every outcome row also records a code version:
a hash of `src/exomoons/*.py`, the five scripts that produce and score the holdout, the lockfile and the Pandora version. A stage
does not resume rows from other code, and the evaluation rejects detection and screening rows from different code.
New protocols bind the raw data, summaries and ranked table at selection. Stage B includes shared and v2
refits and reports bounds over all planned placements. Older differential protocols skipped shared refits.
Both designs omit v1-only refits for prospective v2 evaluation.

```sh
uv run python scripts/gauntlet_v2_e2e.py select-holdout 1
uv run python scripts/gauntlet_v2_e2e.py run-holdout detect 8
uv run python scripts/gauntlet_v2_e2e.py run-holdout screen 8
uv run python scripts/gauntlet_v2_validate.py holdout
```

The first holdout (2026-12-03, code `code:e535084281765005`) placed 58 Kepler and 76 TESS injections on 10 new
stars per mission. `v2/holdout/retention.json` holds the counts below for injections with ln B ≥ 3. Intervals are exact
binomial 95% intervals that treat trials as independent. Injections on one star are correlated, so the true
uncertainty is wider.

| Check (frozen settings) | Kepler | TESS |
|---|---:|---:|
| Rest-of-transits z, season or sector, static bump (each) | 29/29 (≥ 88%) | 31/31 (≥ 89%) |
| Epoch consistency = installed gate | 29/29 (≥ 88%) | 29/31 (79–99%), both on TOI-2020.01 |
| Pandora's epoch jackknife, which the gate replaces | 29/29 | 22/31 (52–86%) |
| `aligned_s` alone rejects | 1/29 (0.1–18%) | 5/31 (5.5–34%), five stars |
| All differential screening checks pass | 22/29 | 19/31 |

The holdout is too small to confirm a 2% loss per statistic. The independent-trial intervals
cannot establish host-population loss limits. The gate kept more injections than the jackknife on TESS. It does not support the
`aligned_s` exception on TESS. Development (14/121, 11.6%) and holdout (5/31) both place its lone cost above 5%. On
Kepler, the descriptive pooled cost of 8/160 combines development and holdout. Other screening losses come from general flags. In TESS, the
archive TTV flag rejects all five moons injected on TOI-791.01. The switches stay as frozen. Any change needs a new
protocol and new stars.

**Kepler run** (`src/exomoons/kepler.py`): `EXOMOONS_RUN=kepler uv run python -m exomoons.kepler catalog` builds the
planet list from the NASA Exoplanet Archive's cumulative KOI table (CONFIRMED and CANDIDATE) plus confirmed Kepler
planets that are not KOIs (Kepler-1708 b, whose epoch the archive lacks, is set from its two transits), and two
samples: `giants` (Kipping et al. 2022's cool-giant cuts: 0.5-2 Jupiter radii and insolation < 1, Teq < 300 K or
P > 400 d, plus the benchmark systems Kepler-1625 b, Kepler-1708 b, Kepler-1513 b and Kepler-150 f) and `p10`
(every planet with P >= 10 d). `... kepler download giants|p10 [threads]` fetches the long-cadence PDCSAP light
curves from MAST's per-star directories. Star ids in the `tic` columns are KIC numbers; times are converted to the
pipeline's BTJD frame (negative for Kepler); the `sector` column holds the quarter. Two transits suffice to be
searched (`min_transits=2`), but the refits without the strongest transits need three or more.

**CoRoT run** (`src/exomoons/corot.py`, write-up `results_corot/SUMMARY.md`): `EXOMOONS_RUN=corot uv run python -m
exomoons.corot fetch|list|catalog|download` takes the planetary candidates of Deleuil et al. (2018, VizieR
J/A+A/619/A97) that are planets, unresolved or "wide CCF" (binaries left out) and were observed in a long run, with
TIC stellar parameters and NASA Exoplanet Archive names for the confirmed planets, and fetches their N2 light curves
from the NASA Exoplanet Archive (no light curves there for LRc09, LRc10 and LRa07). Star ids in the `tic` columns
are CoRoT ids; `sector` is the run number (`corot.RUNS`). The N2 files have no systematics correction and no
per-point errors: `corot.read_n2` keeps STATUS 0, bins 32-s cadences to 512 s, takes the error from the
point-to-point scatter, and cuts 0.52 d around every flux jump (hot pixels; `corot.cut_jumps`, known transits
masked) so that the detrending restarts on each side. Then `python -m exomoons.search WORKERS`,
`scripts/corot_rank.py`, `scripts/corot_end_to_end.py`, `scripts/planet_only_fpr.py`, `scripts/corot_figures.py`.

**JWST run** (`src/exomoons/jwst.py`, write-up `results_jwst/SUMMARY.md`): the search and screening on JWST light curves
alone. `EXOMOONS_RUN=jwst uv run python -m exomoons.jwst catalog` takes every planet of a star with a public JWST TSO
visit holding at least half a predicted transit (from the multi-instrument census, `results_multi/coverage.csv`; MAST
lists 716 calibrated TSOs, 650 public), `... jwst download` fetches the STScI stage-3 white-light curves (`_whtlt.ecsv`,
shared with `data/multi/jwst/`) and writes the manifest; `tic` is the TIC id, `sector` the visit number, `product` the
instrument mode. JWST-specific handling (all gated on `MISSION == "jwst"`): white-light columns checked one by one
(the NIRSpec G395H NRS1 white light is broken in 101 of 103 files and every G395M file; `jwst.column_ok`); 60-s bins,
point-to-point errors; per-segment linear baselines with the transits masked where they were measured (TTVs) instead
of the biweight (`jwst.prepare_lightcurve`, installed in place of Pandora's); per-visit red-noise factors; one transit
shape across instrument modes (`jwst.mode_correct`); single-visit planets searched, their signals judged by ln B and
kept in the "cannot be tested" tier; reruns `poly2`, `ramp`, `biweight`, `mask2` (other systematics models) and a
simultaneous GP with a per-segment line and flux steps (`vet._gp_detect_jwst`); timing errors calibrated on the 9
planets with >= 3 timed transits and no known TTVs; free-depth prior per visit from `scripts/depth_scatter.py`
(`depthfit.TAUS["jwst"]`). Then `python -m exomoons.search WORKERS`, `scripts/jwst_rank.py WORKERS`,
`scripts/jwst_end_to_end.py select|run WORKERS`, `scripts/jwst_planet_only_fpr.py` (fakes with the visits' residuals
shifted cyclically: a visit has no room to place the transit elsewhere), `scripts/jwst_figures.py`.

**Multi-instrument study** (write-up `results_multi/SUMMARY.md`; data in `data/multi/`): planets whose transits several
independent instruments detect (Kepler, K2, TESS, CoRoT, CHEOPS, JWST, plus ExoClock's ground-based times), tested for
whether a moon signal found with one instrument is reproduced by the others. Steps:
1. `uv run python -m exomoons.multi census` (one row per planet, `results_multi/coverage.csv`), `... multi sample`
   (planets whose transit >= 2 instruments detect, `sample.csv`), `... multi fetch k2|cheops|jwst|exoclock|kepler`
   (K2SFF + EVEREST from MAST, CHEOPS DRP light curves from DACE's anonymous photometry endpoint, JWST stage-3
   `_whtlt.ecsv`, ExoClock planet pages, Kepler stars the Kepler run never fetched).
2. `EXOMOONS_RUN=kepler2 EXOMOONS_RESULTS_DIR=results_multi uv run python -m exomoons.multi_lc WORKERS` (the search's
   steps on each light-curve instrument separately; Pandora only where the reference runs lack it; products in
   `results_multi/products/<planet>/<instrument>/`), then `... -m exomoons.multi_visit WORKERS` (CHEOPS / JWST visits).
3. `... -m exomoons.multi_joint timing` (per-instrument timing calibration, joint ephemeris tests), `... -m
   exomoons.multi_replicate` (each Pandora moon evaluated on the other instruments), `... -m exomoons.multi_joint stack`
   and `... limits`; `scripts/multi_figures.py`, `scripts/multi_numbers.py`.
Set `NUMBA_NUM_THREADS=1` (and the BLAS variables) for every multi-worker launch.

## Target investigations

[Timing reliability audit](reports/Timing%20reliability%20audit.md) covers the eight TESS timing-only survivors and four historical Kepler timing targets. Run `python -m exomoons.timing_audit --help` for the separate dynamical analysis. The constrained search retains five peaks per mass limit and requires timing and joint p-values below 5% for a screening trigger. TOI-1174 b passes on archived measurements and fails the local refit. The thresholds remain experimental because none of the 16 injected TESS moons triggered and one planet-only series did. Discovery rankings and photometric counts are unchanged.

[KOI-4636.01 signal analysis](reports/KOI-4636.01%20signal%20analysis.md) examines a dip about ten hours late in Quarter 4. Removing that quarter reduces aligned ln B from 10.92 to 2.46. The report includes the [quarter comparison](research_notes/KOI-4636.01/quarters.png), fitted models and reproduction instructions.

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

## Regression tests

Run `uv run --locked python -m unittest discover -v` from the repository root. The suite uses Python's built-in
`unittest` and synthetic data for the Pandora likelihood checks. Pandora is pinned to 2.1 because the depth and
density-cap integrations use its private sampler interface.

## Methods in brief

- **Light curves**: SPOC PDCSAP flux (2-min) with lightkurve's default quality mask; TESS-SPOC or QLP
  full-frame-image flux (30 min in sectors 1-26, 10 min in 27-55, 200 s from 56) as fallback. Normalised
  per sector. Transit models and Pandora average over each exposure (midpoint spacing at most 60 seconds).
- **One depth across data products** (`dilution.py`): the products correct for light from neighbouring
  stars differently, so a transit can be shallower in one product (early QLP sectors: often 0.4-0.5x the
  SPOC depth). Each (product, cadence) group whose depth differs from SPOC 2-min by more than 3 sigma and
  5 % is rescaled about the out-of-transit level (dropped if off by more than 3x) before the moon tests.
- **Detrending**: Pandora's `prepare_lightcurve` (wotan biweight, window 4 x T14, transit masked; noise
  with a red-noise factor beta). Other planets' transits are removed first.
- **TTV / TDV**: each transit is fitted with the global transit shape (shift, stretch, depth, local
  line). Errors are the larger of the curvature error and the joint grid profile width over timing and stretch. Chi-square tests against a linear ephemeris / constant duration, with errors
  calibrated on the population of single-planet systems and a leave-one-out check. The population
  scale brings the median chi-square CDF to 0.5 when inflation is needed, including scales above 50.
- **Stacking test (orbital sampling effect)**: the flux around the planet's transits is stacked in the
  planet's frame and fitted with the average moon-dip profile (arcsine-distributed moon positions)
  for moon distances up to 0.49 Hill radii. The null distribution comes from the same light curve
  stacked at transit-free times.
- **Photodynamical test**: the repository’s Pandora 2.1 adapter (planet+moon vs planet-only Bayes factor with an epoch
  jackknife; candidate at ln B > 3 with the jackknife passed), then Pandora's full `NestedSampler` for
  candidates that survive vetting.
- **Planet mass**: use a measured catalog mass when available. Otherwise, use the fitted radius with
  the Chen & Kipping relation and a continuous transition to a Jupiter-mass fallback from 10 to 14 Earth
  radii. The same mass sets the moon-mass prior and the Hill radius. Existing search products record
  the mass used at fit time, so applying the updated prior to those targets requires a new search.
- **Moon-specific evidence** (vetting, added in the full-archive run): independent uniform priors allow mass up to half the nominal
  planet mass and radius from zero to 0.7 times the nominal planet radius. The sampled mass ratio can reach one, so changes in the planet's own transit times or shape can earn a large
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
  without a moon, placed at other times of the real light curve, each fake with its own first-pass cadence rejection;
  run on the signals that pass every rejecting test. Review figures: `scripts/review_figures.py`.
- **Stacked timing** (`vet.stack_timing`) is recorded as a diagnostic only: on Kepler control planets it flagged
  73 % at p < 0.01, so it cannot separate timing variations from noise in shallow stacks.
- Scripts of the Kepler study (search, ranking, injections, false alarms, figures) are in `scripts/`; the write-up
  is `results_kepler2/SUMMARY.md` (first run: `results_kepler/SUMMARY.md`).
- **First-pass cadence rejection** (`search.first_pass_trend`, `search.long_runs`): cadences more than 5 sigma above
  the first-pass trend are dropped only in runs of at most 1 h (cosmic rays, short flares). On fast-varying stars the
  trend lags beside the masked transits, and the old rule cut hours of good data there, which Pandora's detrending
  turned into moon-like dips (Kepler-318 c). `scripts/first_pass_check.py` lists the planets the rule changes.
- **Per-transit fits** need 8 points per window (`transit.MIN_PTS_TRANSIT`; 20 dropped every Kepler transit
  shorter than ~3.3 h).
- **Screening in the final runs** (`vet.flags`, `vet.part_rejects`): a rerun that would reject is retried at
  Pandora's 0.999 recall preset (`search.detect_screen`); a search fit at a planet prior edge is refitted, with all
  its reruns, with wider planet priors, and only a planet-only fit still at an edge rejects; the aligned test
  rejects when the moon transit is lost, and its refit without the strongest transit needs ln B >= 2.8
  (`vet.ALIGNED_DROP1_MIN`, 90 % of injected moons kept); flags about one channel reject only that channel;
  centroid shifts reject only when they follow the flux; crowding and momentum dumps are cautions; two-transit
  signals that cannot be refitted go to a "cannot be tested" tier. Depth by Kepler season and a depth trend are
  recorded (`depth_season_sigma`, `depth_trend_sigma`) but reject nothing.
- **End-to-end completeness** (`scripts/kepler_end_to_end.py`, Kepler and, with `EXOMOONS_RUN=all2`, TESS with
  its own period bins): moons injected into real light curves and run through the search, signal selection and the
  whole screening; the stored records let flag rules be re-applied (`scripts/kepler_e2e_summary.py`).
- **Moon locked to the planet** (diagnostic, found after reviewing the survivors): the fitted moon period divides
  the planet's to within 5 % of an integer for 32-36 % of real Pandora signals (46 % at ln B > 30) but for 11 % of
  injected moons that Pandora finds. A locked moon sits at the same place at every transit, so Pandora can use it to
  model the transit's shape or slow depth changes between sectors. Recorded, not used to reject (see
  `results_all2/SUMMARY.md`).
- **Free transit depth per sector or quarter** (`depthfit.py`, the `depth` rerun, added after the review of both
  final runs): a depth factor per (sector, cadence) group multiplies the transit in both of Pandora's models and is
  integrated out in closed form inside Pandora's compiled sampler, so depth steps between sectors (contamination,
  each product's correction) no longer count as a moon. Prior from the depth spread of ordinary planets
  (`scripts/depth_scatter.py`: a crowding-dependent core plus a heavy tail); cost from the end-to-end injections
  (`scripts/depth_rerun.py`: 0 of 10 TESS and 1 of 30 Kepler passing moons lost). It removes 5 of 16 TESS and 2 of 13
  Kepler survivors. Depth-matched planet-only fakes (`planet_only_fpr.py`, `FPR_DEPTH_MATCH=1`) give each fake the
  real transit's per-sector depth; the constant-depth fakes cannot reproduce such changes.
- **Depth consistency** compares each covered epoch and eligible sector with the remaining observations.
  The nominal depth envelope uses a factor of 1.49. Bonferroni correction covers both directions and the
  comparisons in each call. The model assumes independent Gaussian depth errors. Depth steps between
  sectors are checked separately. Correlated noise and uncertain transit times require empirical calibration.
