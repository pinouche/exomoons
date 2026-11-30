"""Screen every signal of the current run (EXOMOONS_RUN) again with the current screening code, keeping the run's
search results and calibration: rank.vet_all(rerun_all=True) on all planets with a signal, then rank.combine.
The previous vetting_raw.csv and candidates.csv are kept as *_before_<TAG>.csv.
Usage: rescreen_signals.py WORKERS TAG"""
import shutil
import sys
import warnings

import pandas as pd

warnings.filterwarnings("ignore")

if __name__ == "__main__":
    from exomoons import rank, vet
    from exomoons.config import RESULTS
    workers, tag = int(sys.argv[1]), sys.argv[2]
    for f in ["vetting_raw.csv", "candidates.csv"]:
        shutil.copy(RESULTS / f, RESULTS / f.replace(".csv", f"_before_{tag}.csv"))
    vet.PANDORA_PARTS = ["wide", "aligned", "drop2", "drop1", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp", "wing"]
    df = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    cand = df[df.n_channels > 0].sort_values(["n_channels", "dlnz"], ascending=False)
    print(f"{len(cand)} planets with a signal", flush=True)
    v = rank.vet_all(cand, workers, rerun_all=True)
    v.to_csv(RESULTS / "vetting_raw.csv", index=False)
    m = rank.combine(cand, v)
    old = pd.read_csv(RESULTS / f"candidates_before_{tag}.csv", low_memory=False).set_index("pid")
    m = m.set_index("pid")
    was = old.survives.reindex(m.index).fillna(False).astype(bool)
    cols = [c for c in ["pl_name", "rp_re", "g_P", "n_epochs", "dlnz", "dlnz_wide", "dlnz_aligned", "dlnz_gp",
                        "dlnz_wing", "strong", "cautions"] if c in m]
    pd.set_option("display.width", 250)
    print("survivors:\n", m.loc[m.survives, cols].to_string(float_format=lambda x: f"{x:.3g}"))
    print("new:", list(m.index[m.survives & ~was]), " lost:", list(m.index[~m.survives & was]))
