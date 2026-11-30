"""Exomoon search in recent TESS light curves.

Stages (run in order with `uv run exomoons <stage>`):
  catalog   build results/planets.csv and results/targets.csv from data/catalogs/
  download  fetch light curves for the targets into data/raw/ (resumable), write the run's manifest
  search    per-planet timing, stacking and Pandora tests -> results/search_results.csv
  rank      calibrate, select signals, vet them -> results/candidates.csv
  inject    injection-recovery on given planet ids -> results/injections.csv
  report    figures in results/figures/
"""
import sys


def main() -> None:
    stage = sys.argv[1] if len(sys.argv) > 1 else ""
    args = sys.argv[2:]
    if stage == "catalog":
        from .catalog import build
        build()
    elif stage == "download":
        from .download import run
        run(workers=int(args[0]) if args else 16)
    elif stage == "search":
        from .search import run_all
        run_all(workers=int(args[0]) if args else 14)
    elif stage == "rank":
        from .rank import run
        run()
    elif stage == "inject":
        from .inject import run
        run(args)
    elif stage == "report":
        from .report import run
        run()
    else:
        print(__doc__)
