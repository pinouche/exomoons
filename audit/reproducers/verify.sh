#!/bin/sh
set -eu
d=$(mktemp -d)
export NUMBA_CACHE_DIR=$d MPLCONFIGDIR=$d PYTHONDONTWRITEBYTECODE=1 PANDORA_QUIET=1 EXOMOONS_RUN=all2_rerun EXOMOONS_GAUNTLET=v1
unset EXOMOONS_RESULTS_DIR EXOMOONS_V2_DECISIONS EXOMOONS_DEPTH_PRIOR EXOMOONS_DEPTH_CALIBRATION EXOMOONS_MANIFEST
for f in edges deps_cap deps_gp deps_lens; do
 echo "$f"
 NUMBA_DISABLE_JIT=1 .venv/bin/python audit/reproducers/$f.py
done
for f in legacy_resume legacy_timing v2_c3; do
 echo "$f"
 .venv/bin/python audit/reproducers/$f.py
done
for r in all2_rerun kepler2_rerun; do
 EXOMOONS_RUN=$r PYTHONPATH=src:scripts .venv/bin/python audit/reproducers/v2.py
done
