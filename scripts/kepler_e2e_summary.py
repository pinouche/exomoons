"""Conditional trigger and screening fractions on selected hosts from the end-to-end injections (results_kepler/e2e_injections.csv).
The flag rules are re-applied from each injection's stored record (vet.flags + vet.split_flags), so the table
reflects the current rules. Stages: signal (any channel after calibration), Pandora signal, survives the screening,
strong (survives and the moon's own transits are seen outside the planet's).
Usage: kepler_e2e_summary.py   -> results_kepler/e2e_summary.csv, e2e_flag_counts.csv and a printed table"""
import json
import warnings
from collections import Counter

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def reapply(d):
    from exomoons import vet
    surv, strong, flags, caut, unt = [], [], [], [], []
    for _, r in d.iterrows():
        if r.stage != "screening" or not isinstance(r.record, str):
            surv.append(False), strong.append(False), flags.append(""), caut.append(""), unt.append(False)
            continue
        m = json.loads(r.record)
        rej, cau = vet.screen_flags(m)
        unt.append(bool(rej) and all(x.startswith(vet.UNTESTABLE) for x in rej))
        surv.append(not rej)
        strong.append((not rej) and vet._yes(m.get("cand_wing")))
        flags.append(" ; ".join(rej)), caut.append(" ; ".join(cau))
    d = d.copy()
    d["survives_now"], d["strong_now"], d["flags_now"], d["cautions_now"] = surv, strong, flags, caut
    d["untestable_now"] = unt
    return d


if __name__ == "__main__":
    from exomoons.config import MISSION, RESULTS
    from kepler_end_to_end import P_BINS, P_BINS_TESS, R_BINS
    d = pd.read_csv(RESULTS / "e2e_injections.csv")
    if "record" not in d:
        d["record"] = None
    t = pd.read_csv(RESULTS / "e2e_targets.csv").set_index("pid")
    if d.stage.eq("error").any():
        raise ValueError(f"{d.stage.eq('error').sum()} injection jobs failed; retry them before scoring")
    if d.duplicated(["pid","seed","r_moon_re","a_frac"]).any() or not d.pid.isin(t.index).all():
        raise ValueError("Duplicate or unexpected injection trials")
    if (d.stage.eq("detection") & d.get("why",pd.Series(index=d.index,dtype=object)).ne("no signal")).any() or (
            d.stage.eq("screening") & d.get("record", pd.Series(index=d.index,dtype=object)).isna()).any():
        raise ValueError("Finish screening before scoring")
    d = reapply(d)
    d["baseline_trigger"] = d.pid.map(t.n_channels).gt(0)
    d["rp_re"] = d.pid.map(t.rp_re)
    d["P"] = d.pid.map(t.period_cat)
    channels = ["sig_pandora", "sig_ttv", "sig_tdv", "sig_ose"]
    d["signal"] = d.reindex(columns=channels).eq(True).any(axis=1)
    d["pandora"] = d.get("sig_pandora",pd.Series(False,index=d.index)).eq(True)
    period_bins = P_BINS_TESS if MISSION == "tess" else P_BINS
    d["rp_bin"] = pd.cut(d.rp_re, [lo for lo, _ in R_BINS] + [R_BINS[-1][1]], right=False)
    d["P_bin"] = pd.cut(d.P, [lo for lo, _ in period_bins] + [period_bins[-1][1]], right=False)
    stages = ["signal", "pandora", "survives_now", "strong_now", "untestable_now"]
    rows = []
    for key, grp in [("baseline trigger", "baseline_trigger"), ("moon radius", "r_moon_re"), ("Hill fraction", "a_frac"), ("planet radius", "rp_bin"),
                     ("period", "P_bin")]:
        for val, g in d.groupby(grp, observed=True):
            rows.append(dict(by=key, value=str(val), n=len(g), hosts=g.pid.map(t.tic).nunique(), **{s: g[s].mean() for s in stages}))
    rows.append(dict(by="all", value="all", n=len(d), hosts=d.pid.map(t.tic).nunique(), **{s: d[s].mean() for s in stages}))
    out = pd.DataFrame(rows)
    out.to_csv(RESULTS / "e2e_summary.csv", index=False)
    pd.set_option("display.width", 200)
    print(out.to_string(index=False, float_format=lambda x: f"{x:.2f}"))
    tab = d.pivot_table(index="r_moon_re", columns="a_frac", values="survives_now", aggfunc=["mean", "size"])
    print("\nsurvives, by moon radius (rows) and Hill fraction (columns):\n", tab.round(2).to_string())
    scr = d[d.stage == "screening"]
    cnt = Counter(f for fl in scr.flags_now.fillna("") for f in fl.split(" ; ") if f)
    only = Counter(fl for fl in scr.flags_now.fillna("") if fl and " ; " not in fl)
    fc = pd.DataFrame([dict(flag=f, n_any=n, n_only=only.get(f, 0)) for f, n in cnt.most_common()])
    fc.to_csv(RESULTS / "e2e_flag_counts.csv", index=False)
    print(f"\n{len(scr)} injected moons reached the screening; flags that reject them (any / as the only one):")
    print(fc.to_string(index=False))
    d.drop(columns=["record"]).to_csv(RESULTS / "e2e_scored.csv", index=False)
