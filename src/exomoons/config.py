"""Paths and constants shared by the pipeline.

Two runs share the downloaded files in data/raw but keep separate manifests and results. Pick one with
the environment variable EXOMOONS_RUN:
  all2_rerun (default)  sectors 1-108, results_all2_rerun/ (the full TESS archive searched again from the raw light
                        curves and screened end to end, as Codex ran it; the reference TESS result)
  recent            sectors 96-108, results/      (the first search)
  all               sectors 1-108,  results_all/  (the full TESS archive)
  all2              sectors 1-108,  results_all2/ (the same, final: re-searched where the fixes matter; published record)
  kepler, kepler2   Kepler quarters 0-17, results_kepler/ (first run), results_kepler2/ (final; published record)
  kepler2_rerun     Kepler quarters 0-17, results_kepler2_rerun/ (searched again from the raw light curves and screened
                    end to end, as Codex ran it; the reference Kepler result)
  corot             CoRoT long runs LRa01-LRa06 and LRc01-LRc08 (all the NASA archive serves), results_corot/
  jwst              JWST transit observations (public TSOs, 2022-2026), results_jwst/
"""
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data"
CATALOGS = DATA / "catalogs"          # downloaded catalogs (untrusted input)
MAST_SCRIPTS = DATA / "mast_scripts"  # MAST bulk-download scripts: parsed, never executed
RAW = DATA / "raw"                    # downloaded FITS light curves, one folder per sector
TPF = DATA / "tpf"                    # target pixel files, only for vetted candidates

_RUNS = {
    "recent": dict(sectors=range(96, 109), results="results", manifest="manifest.csv", t_mid=4100.0),
    "all": dict(sectors=range(1, 109), results="results_all", manifest="manifest_all.csv", t_mid=2700.0),
    # Kepler prime mission, quarters 0-17 (May 2009 - May 2013). Star ids in the 'tic' columns are KIC
    # numbers; times are converted to the same BTJD frame (negative for Kepler); 'sector' holds the quarter.
    # Two transits are enough to search: Kepler's long-period giants often have only two.
    "kepler": dict(sectors=range(0, 18), results="results_kepler", manifest="manifest_kepler.csv", t_mid=-1267.0,
                   mission="kepler", min_transits=2),
    # the final Kepler run: the same data and sample, searched again after the per-transit fits stopped requiring
    # 20 points per transit window (a TESS 2-min setting that left 18 % of Kepler planets without any per-transit
    # fit at the 29.4-min cadence); results_kepler keeps the first run
    "kepler2": dict(sectors=range(0, 18), results="results_kepler2", manifest="manifest_kepler.csv", t_mid=-1267.0,
                    mission="kepler", min_transits=2, clip_run_max_s=3600),
    # The reference Kepler run: kepler2's data and settings, every star searched again with the current code and screened
    # end to end, as Codex ran it from 2026-12-01 (scripts/kepler_search.py, then scripts/kepler_shortlist_rerun.py;
    # results_kepler2 is kept as the published record it compares with). Its free-depth prior is remeasured on these
    # light curves by the driver (depth_prior_range.json in the results directory), read by depthfit.group_taus.
    "kepler2_rerun": dict(sectors=range(0, 18), results="results_kepler2_rerun", manifest="manifest_kepler.csv",
                          t_mid=-1267.0, mission="kepler", min_transits=2, clip_run_max_s=3600,
                          depth_calibration="depth_prior_range.json"),
    # the final TESS full-archive run: results_all copied, then the planets that the per-transit point minimum or
    # the stellar-mass fit windows could change searched again, and every signal screened with the final screening
    "all2": dict(sectors=range(1, 109), results="results_all2", manifest="manifest_all.csv", t_mid=2700.0,
                 clip_run_max_s=3600),
    # The default run: the full TESS archive searched again from the raw light curves with the current code and
    # screened end to end, as Codex ran it on 2026-12-01 (results_all2_rerun/SUMMARY.md; results_all2 is kept as the
    # published record it compares with). all2's settings, plus two inputs that live in the results directory:
    #   manifest=None     -> <results>/lightcurve_manifest.csv, written by scripts/tess_lightcurve_manifest.py: only
    #                        genuine single-sector light curves (manifest_all.csv counted 818 multi-sector validation
    #                        products and 1 pixel file as sector coverage)
    #   depth_calibration -> the free-depth prior remeasured on these light curves (scripts/depth_scatter.py,
    #                        scripts/depth_prior_range.py), read by depthfit.group_taus
    "all2_rerun": dict(sectors=range(1, 109), results="results_all2_rerun", manifest=None, t_mid=2700.0,
                       clip_run_max_s=3600, depth_calibration="depth_prior_refit.json"),
    # CoRoT long runs (2007-2012, src/exomoons/corot.py): star ids in the 'tic' columns are CoRoT ids, 'sector' holds
    # the run number (corot.RUNS, chronological), times in the BTJD frame (negative). Final-run settings from the
    # start: per-transit minimum 8, first-pass rule with clip_run_max_s, two transits enough to be searched.
    "corot": dict(sectors=range(1, 27), results="results_corot", manifest="manifest_corot.csv", t_mid=-1850.0,
                  mission="corot", min_transits=2, clip_run_max_s=3600),
    # JWST transit observations only (src/exomoons/jwst.py, results_jwst/): star ids in the 'tic' columns are TIC ids,
    # 'sector' holds the visit number (all public JWST TSO visits holding a transit, in time order), 'product' the
    # instrument mode. Single-visit planets are searched (min_transits=1); final-run settings otherwise.
    "jwst": dict(sectors=range(1, 1000), results="results_jwst", manifest="manifest_jwst_run.csv", t_mid=3250.0,
                 mission="jwst", min_transits=1, clip_run_max_s=3600),
}
RUN = os.environ.get("EXOMOONS_RUN", "all2_rerun")
_cfg = _RUNS[RUN]
SECTORS = list(_cfg["sectors"])
RESULTS = ROOT / os.environ.get("EXOMOONS_RESULTS_DIR", _cfg["results"])
if os.environ.get("EXOMOONS_MANIFEST"):
    MANIFEST = Path(os.environ["EXOMOONS_MANIFEST"])
elif _cfg["manifest"] is None:  # the run writes its own manifest into its results directory
    MANIFEST = RESULTS / "lightcurve_manifest.csv"
else:
    MANIFEST = DATA / _cfg["manifest"]
# Prior of the free transit depth per group (depthfit.group_taus): a JSON from scripts/depth_prior_range.py, or None
# for the constants in depthfit.TAUS. EXOMOONS_DEPTH_CALIBRATION overrides the run's file.
if os.environ.get("EXOMOONS_DEPTH_CALIBRATION"):
    DEPTH_CALIBRATION = Path(os.environ["EXOMOONS_DEPTH_CALIBRATION"])
elif _cfg.get("depth_calibration"):
    DEPTH_CALIBRATION = RESULTS / _cfg["depth_calibration"]
else:
    DEPTH_CALIBRATION = None
T_MID_BTJD = _cfg["t_mid"]  # middle of the run's time span [BTJD]; used to compare catalog ephemerides
MISSION = _cfg.get("mission", "tess")
MIN_TRANSITS = _cfg.get("min_transits", 3)
# The first pass rejects cadences more than 5 sigma above its trend. On fast-varying stars the trend lags beside the
# masked transits and whole runs of good data were rejected there (Kepler-318 c: up to 5 h on one side of a transit),
# which Pandora's detrending then bridged into a false moon. With clip_run_max_s set, only runs of rejected cadences
# lasting at most this long (cosmic rays, short flares) stay rejected; None keeps the first runs' rule (all, kepler).
CLIP_RUN_MAX_S = _cfg.get("clip_run_max_s")
# Depth correction before the moon tests (dilution.correct). "group" (every run so far): a (product, cadence) group
# is rescaled only when its depth differs from the reference by > 3 sigma and > 5 %. "sector": every (sector,
# product, cadence) group is put on the reference depth, however small the difference, so that a moon cannot be used
# to fit depth changes between sectors (Pandora signals with moon periods dividing the planet's: see dilution.py).
# Set with the environment variable EXOMOONS_DIL.
DIL_MODE = os.environ.get("EXOMOONS_DIL", _cfg.get("dil_mode", "group"))
if DIL_MODE not in ("group", "sector"):
    raise ValueError(f"EXOMOONS_DIL must be 'group' or 'sector', not {DIL_MODE!r}")
# Screening rule set (EXOMOONS_GAUNTLET): "v1" (default; the rules of every published run) or "v2" (added 2026-12-02,
# src/exomoons/gauntlet2.py): the evidence-consistency test in place of Pandora's epoch jackknife and of the refits
# without the strongest transits, the aligned test with shrunk timing offsets, the density cap and the static-bump
# test. v2 computes the consistency test in the search; runs searched before it read RESULTS/v2/real_consist.csv.
GAUNTLET = os.environ.get("EXOMOONS_GAUNTLET", "v1")
if GAUNTLET not in ("v1", "v2"):
    raise ValueError(f"EXOMOONS_GAUNTLET must be 'v1' or 'v2', not {GAUNTLET!r}")
RAW_KEPLER = DATA / "raw_kepler"        # downloaded Kepler light curves (untrusted input), one folder per star

BTJD0 = 2457000.0  # TESS time = BJD_TDB - 2457000
BKJD0 = 2454833.0  # Kepler time = BJD_TDB - 2454833

MAST_BULK = "https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh"
MAST_DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file/?uri={uri}"
