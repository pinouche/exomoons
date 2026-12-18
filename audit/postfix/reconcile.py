"""Reconcile C3 reports into a NEW directory without changing the frozen campaign."""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd


def reconcile(root):
    recovery = pd.read_csv(root/"recovery_test.csv").set_index("case_id", verify_integrity=True)
    planned = pd.read_csv(root/"cases/inj_test.csv").set_index("case_id", verify_integrity=True)
    results = pd.read_csv(root/"cases/inj_test_results.csv",low_memory=False).set_index("case_id",verify_integrity=True)
    if set(planned.index) != set(results.index) or not planned.index.isin(recovery.index).all():
        raise ValueError("Incomplete or unexpected case IDs")
    keys = ["pid", "tic", "seed", "r_moon_re", "a_frac"]
    for table in (results, recovery):
        pd.testing.assert_frame_equal(planned[keys],table.loc[planned.index,keys],check_dtype=False)
    recovery = recovery.rename(columns={k:"historical_"+k for k in ("dlnz","per_moon_d","moon_depth_ppm")})
    recovery["case_dlnz"] = results.dlnz
    recovery["evidence_source"] = np.where(recovery.index.isin(results.index),"case","stored detection")
    recovery["dlnz"] = recovery.case_dlnz.where(recovery.evidence_source.eq("case"),recovery.historical_dlnz)
    recovery.loc[results.index,"status"] = results.status
    recovery["kept"] = recovery.status.eq("survivor")
    recovery["pending"] = recovery.status.isna() | recovery.status.isin(["pending","unresolved","error"])
    return recovery


def main(out):
    out.mkdir(parents=True,exist_ok=False)
    for mission in ("kepler","tess"):
        root = Path("results_corrected")/mission
        r = reconcile(root)
        r.to_csv(out/f"{mission}_recovery.csv")
        print(mission,len(r),r.kept.sum(),"crossings",(r.historical_dlnz.ge(3)!=r.dlnz.ge(3)).sum())
        rows = []
        for radius, group in r.groupby("r_moon_re"):
            host = group.loc[~group.pending].groupby("tic").kept.mean()
            width = np.sqrt(np.log(40)/(2*len(host))) if len(host) else np.nan
            rows.append(dict(radius=radius,n=len(group),pending=int(group.pending.sum()),hosts=len(host),
                             kept=int(group.kept.sum()),equal_host=host.mean(),
                             lower=np.clip(host.mean()-width,0,1),upper=np.clip(host.mean()+width,0,1),
                             interval="Hoeffding, independent hosts, resolved cases only"))
        pd.DataFrame(rows).to_csv(out/f"{mission}_by_radius.csv",index=False)
        d = pd.read_csv(root/"candidates_diagnostics.csv")
        d = d.rename(columns={k:"historical_"+k for k in ("a_over_hill","physical","physical_why")})
        d["hill_pair_proxy"] = np.cbrt(3*(d.moon_per_d/d.period)**2)
        d["hill_planet_proxy"] = d.hill_pair_proxy*np.cbrt(1+d.mass_ratio)
        d.to_csv(out/f"{mission}_hill.csv",index=False)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("out",type=Path)
    main(parser.parse_args().out)
