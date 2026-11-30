"""Kepler-318 c: per-transit census -> results_kepler/k318c/epoch_census.csv: the share of the original moon evidence
(Pandora's per-epoch delta chi^2 from the search's jackknife), the longest hole in the used cadences within +-11 h of
mid-transit and within the fit window, how much of it the first-pass rejection made (runs of rejected cadences), the
distance to the nearest long data gap, and the per-epoch residuals of both detrendings (window_resid.csv)."""
import json
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

if __name__ == "__main__":
    import k318c_common as K
    from exomoons import search
    from exomoons.config import RESULTS
    c = K.context()
    g, lcd, keep, st = c["g"], c["lcd"], c["keep"], c["st"]
    t_all, ok0 = lcd.time, st["ok0"]
    bmask = K.other_planets_keep(c)
    s = json.loads((search.OUT / search.safe_name(K.PID) / "summary.json").read_text())
    jk = s["extra"]["jackknife"]
    dchi2 = dict(zip(jk["epochs"], jk["dchi2_epochs"]))
    w = pd.read_csv(RESULTS / "k318c" / "window_resid.csv")
    w = w[w.kind == "transit"].set_index("epoch")
    ts = np.sort(t_all)
    big = np.where(np.diff(ts) > 0.25)[0]
    _, dropped, _ = K.gap_clean(K.keep_for(c, "fix")[0], t_all, g["T0"], g["P"])
    rows = []
    for n in range(-200, 200):
        tc = g["T0"] + n * g["P"]
        if not (np.abs(t_all - tc) < 0.2).any():
            continue

        def longest(sel, half):
            a = np.sort(t_all[sel & (np.abs(t_all - tc) < half)])
            e = np.concatenate([[tc - half], a, [tc + half]])
            return 24 * float(np.max(np.diff(e)))
        near = np.abs(t_all - tc) < K.HOLE_REACH_D
        rej = ~ok0 & near
        dist = min([0.0 if ts[i] <= tc <= ts[i + 1] else min(abs(tc - ts[i]), abs(tc - ts[i + 1])) for i in big])
        rows.append(dict(epoch=n, quarter=int(np.median(lcd.sector[np.abs(t_all - tc) < 0.5])), dchi2=dchi2.get(n),
                         hole_h=longest(keep, K.HOLE_REACH_D), hole_win_h=longest(keep, 0.195),
                         hole_raw_h=longest(np.ones(len(t_all), bool), K.HOLE_REACH_D),
                         hole_fix_h=longest(K.fixed_ok(ok0, st["flat0"]) & bmask, K.HOLE_REACH_D),
                         n_rejected=int(rej.sum()), rejected_h=24 * 29.4 / 1440 * int(rej.sum()),
                         other_planet_near=bool((~bmask & near).any()), dist_long_gap_d=dist,
                         dropped_fixclean=n in dropped,
                         bw_resid_ppm=1e6 * w.bw.get(n, np.nan), gp_resid_ppm=1e6 * w.gp.get(n, np.nan)))
    E = pd.DataFrame(rows)
    E.to_csv(RESULTS / "k318c" / "epoch_census.csv", index=False)
    tot = E.dchi2.sum()
    for name, m in [("any rejected cadence within +-11 h", E.n_rejected > 0),
                    ("hole > 1 h (search's cadences)", E.hole_h > 1), ("hole > 2 h (search's cadences)", E.hole_h > 2),
                    ("hole > 2 h in the raw data", E.hole_raw_h > 2), ("Kepler-318 b within +-11 h", E.other_planet_near),
                    ("dropped by fixclean", E.dropped_fixclean)]:
        print(f"{name}: {int(m.sum())} transits, {E.dchi2[m].sum() / tot:.0%} of delta chi^2 "
              f"(others: {E.dchi2[~m].sum():.0f})")
    print(E.sort_values("dchi2", ascending=False).head(8)[["epoch", "quarter", "dchi2", "hole_h", "hole_raw_h",
                                                           "hole_fix_h", "n_rejected", "bw_resid_ppm"]].round(1).to_string())
