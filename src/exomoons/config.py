"""Paths and constants shared by the pipeline.

Two runs share the downloaded files in data/raw but keep separate manifests and results. Pick one with
the environment variable EXOMOONS_RUN:
  recent (default)  sectors 96-108, results/      (the first search)
  all               sectors 1-108,  results_all/  (the full TESS archive)
  all2              sectors 1-108,  results_all2/ (the same, final: re-searched where the fixes matter)
  kepler, kepler2   Kepler quarters 0-17, results_kepler/ (first run), results_kepler2/ (final)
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
    # the final TESS full-archive run: results_all copied, then the planets that the per-transit point minimum or
    # the stellar-mass fit windows could change searched again, and every signal screened with the final screening
    "all2": dict(sectors=range(1, 109), results="results_all2", manifest="manifest_all.csv", t_mid=2700.0,
                 clip_run_max_s=3600),
}
RUN = os.environ.get("EXOMOONS_RUN", "recent")
_cfg = _RUNS[RUN]
SECTORS = list(_cfg["sectors"])
RESULTS = ROOT / _cfg["results"]
MANIFEST = DATA / _cfg["manifest"]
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
RAW_KEPLER = DATA / "raw_kepler"        # downloaded Kepler light curves (untrusted input), one folder per star

BTJD0 = 2457000.0  # TESS time = BJD_TDB - 2457000
BKJD0 = 2454833.0  # Kepler time = BJD_TDB - 2454833

MAST_BULK = "https://archive.stsci.edu/missions/tess/download_scripts/sector/tesscurl_sector_{s}_lc.sh"
MAST_DOWNLOAD = "https://mast.stsci.edu/api/v0.1/Download/file/?uri={uri}"
