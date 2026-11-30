"""Rank and vet one Kepler sample's search results (copies search_<which>.csv to search_results.csv first)."""
import shutil
import sys
import warnings
warnings.filterwarnings("ignore")
if __name__ == "__main__":
    from exomoons import rank, vet
    # most Kepler Pandora signals are timing-driven: the aligned test first rejects them in one job (the order
    # changes only which reruns are skipped after a rejection, not which signals survive)
    vet.PANDORA_PARTS = ["wide", "aligned", "drop2", "drop1", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp", "wing"]
    from exomoons.config import RESULTS
    which, workers = sys.argv[1], int(sys.argv[2])
    shutil.copy(RESULTS / f"search_{which}.csv", RESULTS / "search_results.csv")
    rank.run(workers=workers)
