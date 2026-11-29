"""Summarise the Kepler injections: Pandora recovery by moon radius and distance, the no-moon controls, and how many
recovered moons each moon-specific test keeps (aligned + its drop1 refit; outside the transit)."""
import sys
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
if __name__ == "__main__":
    from exomoons.config import RESULTS
    d = pd.read_csv(RESULTS / (sys.argv[1] if len(sys.argv) > 1 else "injections_giants.csv"))
    print(len(d), "runs;", d.get("error", pd.Series(dtype=str)).notna().sum(), "errors")
    ctrl = d[d.r_moon_re == 0]
    print("\nno-moon controls:")
    print(ctrl[["pid", "dlnz", "det_candidate", "jk_passed", "p_ttv", "ose_z"]].to_string(index=False))
    fired = set(ctrl.pid[(ctrl.dlnz > 3).fillna(False)])
    print("controls with ln B > 3 (Pandora not scored on these):", sorted(fired))
    m = d[(d.r_moon_re > 0) & ~d.pid.isin(fired)].copy()
    m["rec"] = m.det_candidate.fillna(False).astype(bool)
    print("\nPandora recovery (detect: ln B > 3 + jackknife), by moon radius [R_earth] x distance [Hill radii]:")
    print(m.pivot_table(index="r_moon_re", columns="a_frac", values="rec", aggfunc="mean").round(2).to_string())
    print(m.groupby("r_moon_re").rec.agg(["mean", "size"]).round(2).to_string())
    r = m[m.rec].copy()
    for k in ["cand_aligned", "aligned_drop1_note", "dlnz_aligned", "dlnz_aligned_drop1", "dlnz_wing", "cand_wing"]:
        if k not in r:
            r[k] = np.nan
    r["aligned_keeps"] = r.cand_aligned.fillna(False).astype(bool) & r.aligned_drop1_note.isna() & (r.dlnz_aligned_drop1 >= 3)
    r["wing_keeps"] = r.cand_wing.fillna(False).astype(bool)
    r["wing_lnb3"] = r.dlnz_wing > 3
    print(f"\nrecovered moons: {len(r)}; aligned test keeps {int(r.aligned_keeps.sum())}; outside-transit test keeps "
          f"{int(r.wing_keeps.sum())} (ln B > 3 there: {int(r.wing_lnb3.sum())}); both: {int((r.aligned_keeps & r.wing_keeps).sum())}")
    print(r.groupby(["r_moon_re", "a_frac"])[["aligned_keeps", "wing_keeps"]].agg(["mean", "size"]).round(2).to_string())
    cols = ["pid", "r_moon_re", "a_frac", "a_moon_rp", "moon_depth_ppm", "dlnz", "dlnz_aligned", "dlnz_aligned_drop1", "dlnz_wing", "cand_wing"]
    print(r[[c for c in cols if c in r]].sort_values(["r_moon_re", "a_frac"]).to_string(index=False, float_format=lambda x: f"{x:.3g}"))
