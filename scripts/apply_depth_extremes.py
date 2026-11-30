"""Add the moon-aware single-transit depth statistics (vet.depth_extremes) to a run's vetting table from the saved
per-transit fits, and re-apply the flags (rank.combine). Prints which signals change."""
import shutil
import warnings
import numpy as np
import pandas as pd
warnings.filterwarnings("ignore")
if __name__ == "__main__":
    from exomoons import rank, search, vet
    from exomoons.config import RESULTS
    shutil.copy(RESULTS / "vetting_raw.csv", RESULTS / "vetting_raw_before_depth_extremes.csv")
    old = pd.read_csv(RESULTS / "candidates.csv", low_memory=False).set_index("pid")
    v = pd.read_csv(RESULTS / "vetting_raw.csv", low_memory=False)
    rows = []
    for pid in v.pid:
        path = search.OUT / search.safe_name(pid) / "transits.csv"
        if not path.exists():
            continue
        t = pd.read_csv(path)
        g = t[t["good"].astype(bool)]
        if len(g) >= 3:
            rows.append(dict(pid=pid, **vet.depth_extremes(g.delta.to_numpy(float), g.delta_err.to_numpy(float))))
    d = pd.DataFrame(rows)
    v = v.drop(columns=[c for c in ["depth_excess_sigma", "depth_deficit_sigma"] if c in v]).merge(d, on="pid", how="left")
    v.to_csv(RESULTS / "vetting_raw.csv", index=False)
    new = rank.combine(v=v).set_index("pid")
    was = old["flags"].fillna("").str.contains("one transit has an anomalous depth")
    print(f"signals with the old anomalous-depth flag: {int(was.sum())}")
    print("  now 'deeper than a moon can make it':", int(new.loc[was[was].index, "flags"].fillna("").str.contains("deeper than a moon").sum()),
          "| 'shallower than the planet alone':", int(new.loc[was[was].index, "flags"].fillna("").str.contains("shallower than the planet alone").sum()))
    gained = new.index[new.survives & ~old["survives"].reindex(new.index).fillna(False).astype(bool)]
    lost = new.index[~new.survives & old["survives"].reindex(new.index).fillna(False).astype(bool)]
    print("survivors before", int(old["survives"].sum()), "after", int(new.survives.sum()), "| new survivors:", list(gained), "| lost:", list(lost))
    print("strong after:", list(new.index[new.strong.astype(bool)]) if "strong" in new else "n/a")
