#!/bin/sh
set -eu
d=$(mktemp -d)
export NUMBA_CACHE_DIR=$d MPLCONFIGDIR=$d PYTHONDONTWRITEBYTECODE=1 EXOMOONS_RUN=all2_rerun EXOMOONS_GAUNTLET=v1
unset EXOMOONS_RESULTS_DIR EXOMOONS_V2_DECISIONS
.venv/bin/python audit/reproducers/core.py
