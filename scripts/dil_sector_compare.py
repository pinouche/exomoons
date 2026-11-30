"""What sector mode (EXOMOONS_DIL=sector) costs and what it buys, from the two runs of the full TESS archive:

cost:    e2e_injections.csv (depth correction of the runs so far) against e2e_injections_dilsector.csv (sector mode,
         kepler_end_to_end.py run W detect-only with E2E_TAG=dilsector): the same injected moons (same seeds), paired.
         Detection = the search's Pandora signal (ln B > 3, jackknife passed: sig_pandora). Scored on the planets
         that are quiet without a moon in both modes (dil_sector_e2e_controls.csv: dil_sector_signals.py ... targets).
benefit: dil_sector_signals.csv (scripts/dil_sector_signals.py): strong real Pandora signals refitted in both modes;
         locked = the moon's period divides the planet's.

Usage: EXOMOONS_RUN=all2 dil_sector_compare.py
"""
import numpy as np
import pandas as pd

from exomoons.config import RESULTS

P_BINS = [1, 5, 10, 25, 2000]


def cost():
    a = pd.read_csv(RESULTS / "e2e_injections.csv")
    b = pd.read_csv(RESULTS / "e2e_injections_dilsector.csv")
    key = ["pid", "r_moon_re", "a_frac", "seed"]
    m = a[key + ["dlnz", "sig_pandora", "stage"]].merge(b[key + ["dlnz", "sig_pandora", "stage"]], on=key,
                                                        suffixes=("_grp", "_sec"))
    m = m[m.stage_grp.isin(["detection", "screening"]) & (m.stage_sec == "detection")].copy()
    t = pd.read_csv(RESULTS / "e2e_targets.csv").set_index("pid")
    r = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False).set_index("pid")
    m["P"] = t.loc[m.pid, "period_cat"].to_numpy()
    m["tr_per_sector"] = (r.loc[m.pid, "n_epochs"] / r.loc[m.pid, "n_sectors"]).to_numpy()
    for c in ["sig_pandora_grp", "sig_pandora_sec"]:
        m[c] = m[c].eq(True)
    m["P_bin"] = pd.cut(m.P, P_BINS)
    n0 = len(m)
    # score only planets that give no Pandora signal without a moon in either mode (a control signal that sector mode
    # removes would otherwise count as a lost moon)
    c = pd.read_csv(RESULTS / "dil_sector_e2e_controls.csv")
    loud = set()
    for mode in ("group", "sector"):
        sig = c[f"{mode}_det_candidate"].eq(True) & (c[f"{mode}_dlnz"] > 3)
        loud |= set(c.pid[sig | c[f"{mode}_dlnz"].isna()])
        print(f"no-moon controls with a Pandora signal ({mode}): {', '.join(c.pid[sig]) or '-'}")
    m = m[~m.pid.isin(loud) & m.pid.isin(c.pid)]
    print(f"Injected moons, paired: {n0} (of {len(a)} / {len(b)}); on planets quiet without a moon: {len(m)}")
    print(f"Pandora detections: {m.sig_pandora_grp.sum()} with the current correction, {m.sig_pandora_sec.sum()} in "
          f"sector mode; lost {int((m.sig_pandora_grp & ~m.sig_pandora_sec).sum())}, "
          f"gained {int((~m.sig_pandora_grp & m.sig_pandora_sec).sum())}")
    g = m.groupby("P_bin", observed=True).agg(n=("pid", "size"), planets=("pid", "nunique"),
                                              tr_per_sector=("tr_per_sector", "median"),
                                              det_grp=("sig_pandora_grp", "sum"), det_sec=("sig_pandora_sec", "sum"))
    print(g.to_string())
    g2 = m.groupby("r_moon_re").agg(n=("pid", "size"), det_grp=("sig_pandora_grp", "sum"),
                                    det_sec=("sig_pandora_sec", "sum"))
    print(g2.to_string())
    d = m[m.sig_pandora_grp]
    ratio = d.dlnz_sec / d.dlnz_grp
    print(f"ln B of the moons detected with the current correction, sector / current: median {ratio.median():.2f} "
          f"(16-84 %: {ratio.quantile(0.16):.2f}-{ratio.quantile(0.84):.2f})")
    return m


def benefit():
    s = pd.read_csv(RESULTS / "dil_sector_signals.csv")
    s = s[s.get("error", pd.Series(index=s.index)).isna() & s.group_dlnz.notna() & s.sector_dlnz.notna()].copy()
    s["grp_sig"] = s.group_det_candidate.eq(True) & (s.group_dlnz > 3)
    s["sec_sig"] = s.sector_det_candidate.eq(True) & (s.sector_dlnz > 3)
    s["drop"] = s.sector_dlnz - s.group_dlnz
    print(f"\nStrong real signals refitted: {len(s)}")
    for lk, q in s.groupby(s.group_locked.eq(True)):
        print(f"  {'locked' if lk else 'not locked'}: n={len(q)}; still a signal in sector mode {q.sec_sig.sum()}; "
              f"ln B sector - current: median {q['drop'].median():+.1f}; fell by > 50 %: "
              f"{int((q.sector_dlnz < 0.5 * q.group_dlnz).sum())}; still locked {int(q.sector_locked.eq(True).sum())}")
    print(f"  locked share among signals: current {s[s.grp_sig].group_locked.mean():.2f}, "
          f"sector mode {s[s.sec_sig].sector_locked.mean():.2f}")
    return s


if __name__ == "__main__":
    for f in (cost, benefit):
        try:
            f()
        except FileNotFoundError as e:
            print(f"skipped {f.__name__}: {e}")
