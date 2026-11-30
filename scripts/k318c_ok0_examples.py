"""Kepler-318 c: the raw flux around the transits that carried most of the original moon evidence, with the first-pass
biweight trend and the cadences that search.first_pass rejected (ok0) -> results_kepler/k318c/ok0_examples.csv"""
import os
import sys

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

if __name__ == "__main__":
    import k318c_common as K
    from exomoons.config import RESULTS
    c = K.context()
    g, lcd, st = c["g"], c["lcd"], c["st"]
    ok0, flat0 = st["ok0"], st["flat0"]
    bmask = K.other_planets_keep(c)
    E = pd.read_csv(RESULTS / "k318c" / "epoch_census.csv").sort_values("dchi2", ascending=False)
    rows = []
    for n in E.epoch.head(4):
        tc = g["T0"] + n * g["P"]
        s = np.abs(lcd.time - tc) < 0.5
        for t, f, fl, o, b in zip(lcd.time[s], lcd.flux[s], flat0[s], ok0[s], bmask[s]):
            rows.append(dict(epoch=int(n), dt_h=24 * (t - tc), flux_ppm=1e6 * (f - 1),
                             trend_ppm=1e6 * (f / fl - 1), rejected=not o, other_planet=not b))
    pd.DataFrame(rows).to_csv(RESULTS / "k318c" / "ok0_examples.csv", index=False)
    print(len(rows), "rows")
