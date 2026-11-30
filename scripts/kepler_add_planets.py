"""Search planets added to the Kepler catalog after the main run (sample_<name>.csv), select their signals with the
run's saved calibration, screen them with every rerun (rank.vet_all(rerun_all=True)) and merge everything into the
run's tables (search_p10.csv, search_results.csv, search_results_ranked.csv, vetting_raw.csv), then re-apply the
flags (rank.combine). Usage: kepler_add_planets.py NAME WORKERS"""
import json
import sys
import warnings
from concurrent.futures import ProcessPoolExecutor

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def job(tic):
    from exomoons import search
    return search.analyse_star_safe(tic)


if __name__ == "__main__":
    from scipy.stats import chi2
    from exomoons import rank, search, vet
    from exomoons.config import RESULTS
    name, workers = sys.argv[1], int(sys.argv[2])
    vet.PANDORA_PARTS = ["wide", "aligned", "drop2", "drop1", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp", "wing"]
    s = pd.read_csv(RESULTS / f"sample_{name}.csv")
    tics = sorted(s.tic.astype(int).unique())
    search._init()
    with ProcessPoolExecutor(workers, initializer=search._init) as ex:
        rows = [r for res in ex.map(job, tics) for r in res]
    new = pd.DataFrame(rows)
    new = new[new.pid.isin(s.pid)]
    print(new[["pid", "status", "n_epochs", "dlnz", "det_candidate"]].to_string(index=False), flush=True)
    for fname in ["search_p10.csv", "search_results.csv"]:
        old = pd.read_csv(RESULTS / fname, low_memory=False)
        pd.concat([old[~old.pid.isin(new.pid)], new], ignore_index=True).to_csv(RESULTS / fname, index=False)
    cal = json.loads((RESULTS / "calibration.json").read_text())
    df = rank.add_context(new.copy())
    for col in ["chi2_ttv", "chi2_tdv", "p_ttv_jk", "p_tdv_jk", "n_good"]:
        if col not in df:
            df[col] = np.nan
    n = df.n_good
    df["p_ttv_cal"] = chi2.sf(df.chi2_ttv / cal["c_ttv"], n - 2)
    df["p_tdv_cal"] = chi2.sf(df.chi2_tdv / cal["c_tdv"], n - 1)
    df["p_ttv_jk_cal"] = chi2.sf(chi2.isf(df.p_ttv_jk, n - 3) / cal["c_ttv"], n - 3)
    df["p_tdv_jk_cal"] = chi2.sf(chi2.isf(df.p_tdv_jk, n - 2) / cal["c_tdv"], n - 2)
    df = rank.select(df)
    ranked = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    pd.concat([ranked[~ranked.pid.isin(df.pid)], df], ignore_index=True).to_csv(RESULTS / "search_results_ranked.csv", index=False)
    cand = df[df.n_channels > 0]
    print(f"{len(cand)} of {len(df)} added planets have a signal", flush=True)
    if len(cand):
        v = rank.vet_all(cand, workers, rerun_all=True)
        vr = pd.read_csv(RESULTS / "vetting_raw.csv", low_memory=False)
        pd.concat([vr[~vr.pid.isin(v.pid)], v], ignore_index=True).to_csv(RESULTS / "vetting_raw.csv", index=False)
    rank.combine()
    c = pd.read_csv(RESULTS / "candidates.csv", low_memory=False)
    show = c[c.pid.isin(s.pid)]
    print(show[["pid", "dlnz", "survives", "flags"]].to_string(index=False) if len(show) else "no added planet has a signal")
