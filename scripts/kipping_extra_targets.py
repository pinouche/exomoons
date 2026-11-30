"""Ephemerides of Kipping et al. (2022)'s 70 cool giants that our catalog lacked (9 non-KOIs from later single- and
double-transit searches, 2 KOIs dispositioned FALSE POSITIVE in the cumulative table), from transit events found in
their light curves (find_single_events.py). For a pair of events the period may be the gap / n if the transits in
between fell into data gaps: each n is kept only if every predicted transit on covered data shows a dip of at least
half the events' depth. The chosen ephemerides are appended to the run's planets.csv and a sample file.
"second": the three K22 targets that are second planets of KOI stars (KIC 6191521.02, 10403228.02, 10525077.02;
found later, run kepler2); 10403228.02 shows only one clear event in the data (a 2.2 % deep, 18-h dip at BKJD 744.8)
and cannot be searched. Writes sample_k22second.csv.
Usage: kipping_extra_targets.py [second]"""
import warnings

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
# events picked from find_single_events.py output [BKJD]; the pair (or triple) with consistent depth and duration
EVENTS = {
    5010054: [356.516, 1260.641], 5184479: [534.138, 1202.763], 5732155: [536.647, 1180.897],
    8508736: [261.348, 942.161], 8681125: [940.182, 1555.265], 9413313: [485.623, 926.623, 1366.401],
    9662267: [481.901, 948.067], 12266600: [612.137, 1590.595], 12454613: [231.622, 1405.456],
    8012732: [391.849, 822.849, 1254.766], 11465813: [209.012, 879.637, 1550.387],
}
# second planets of KOI stars (find_single_events.py, minus the KOI's own transits): KIC 6191521 besides KOI-847.01's
# transits every 80.9 d, two 12-h ~3,500 ppm dips; KIC 10525077 two 18-h ~1,800 ppm dips (KOI-5800.01 is 146 ppm)
EVENTS_SECOND = {6191521: [382.929, 1489.179], 10525077: [335.262, 1189.262]}


def local_depth(t, f, tc, dur):
    """Depth at tc from a local linear baseline (+-3 durations), and the number of in-transit points."""
    near = np.abs(t - tc) < 3 * dur
    intr = np.abs(t - tc) < 0.35 * dur
    oot = near & (np.abs(t - tc) > 0.75 * dur)
    if intr.sum() < 3 or oot.sum() < 10:
        return np.nan, int(intr.sum())
    c = np.polyfit(t[oot] - tc, f[oot], 1)
    base = np.polyval(c, t[intr] - tc)
    return float(np.mean(1 - f[intr] / base)), int(intr.sum())


if __name__ == "__main__":
    from exomoons import catalog, lc
    from exomoons.config import BKJD0, BTJD0, RESULTS
    man = lc.load_manifest()
    ks = pd.read_csv("data/catalogs/kepler_stellar.csv").drop_duplicates("kepid").set_index("kepid")
    import sys
    second = len(sys.argv) > 1 and sys.argv[1] == "second"
    suffix = ".02" if second else ".01"
    rows = []
    for kic, ev in (EVENTS_SECOND if second else EVENTS).items():
        d = lc.load(kic, man)
        t, f = d.time + BTJD0 - BKJD0, d.flux
        ev = np.array(ev)
        dur = 0.5
        deps = [local_depth(t, f, tc, dur)[0] for tc in ev]
        dep = float(np.nanmean(deps))
        span = ev[-1] - ev[0]
        gaps = np.diff(ev)
        best = None
        for n in range(1, 6):
            P = (span / (len(ev) - 1)) if len(ev) > 2 else span / n
            if len(ev) > 2 and n > 1:
                P = span / ((len(ev) - 1) * n)
            T0 = ev[0]
            preds = [T0 + k * P for k in range(int(np.floor((t.min() - T0) / P)), int(np.ceil((t.max() - T0) / P)) + 1)]
            bad = []
            for tc in preds:
                if np.min(np.abs(ev - tc)) < 1.0:  # an observed event (allows timing offsets)
                    continue
                dd, nin = local_depth(t, f, tc, dur)
                if nin >= 3 and np.isfinite(dd) and dd < 0.5 * dep:
                    bad.append(round(tc, 1))
            ok = not bad
            print(f"KIC {kic}: n={n} P={P:.3f} -> {'consistent' if ok else 'transit missing at ' + str(bad[:4])}")
            if ok and best is None:
                best = P  # the longest consistent period (fewest assumed transits hidden in gaps)
            if len(ev) > 2:
                break
        if best is None:
            print(f"KIC {kic}: no consistent period, skipped")
            continue
        s = ks.loc[kic] if kic in ks.index else None
        rs = float(s.radius) if s is not None and np.isfinite(s.radius) else 1.0
        rows.append(dict(pid=f"KIC {kic}{suffix}", tic=kic, toi=np.nan, pl_name=f"KIC {kic}{suffix}", disp="K22 target",
                         period=best, period_err=0.01, t0=ev[0] + BKJD0 - BTJD0, t0_err=0.01, dur_hr=np.nan,
                         depth_ppm=1e6 * dep, rp_re=np.sqrt(max(dep, 0)) * rs * 109.2, mp_me=np.nan, rs=rs,
                         ms=float(s.mass) if s is not None and np.isfinite(s.mass) else np.nan,
                         teff=float(s.teff) if s is not None else np.nan, logg=float(s.logg) if s is not None else np.nan,
                         tmag=float(s.kepmag) if s is not None else np.nan,
                         ra=float(s.ra) if s is not None else np.nan, dec=float(s.dec) if s is not None else np.nan,
                         toi_sectors="", controversial=0, teq=np.nan, insol=np.nan, koi_snr=np.nan, mp_source="",
                         source="K22-second" if second else "K22-events", benchmark="Kipping et al. 2022 target"))
    new = pd.DataFrame(rows)
    pl = pd.read_csv(RESULTS / "planets.csv")
    pl = pl[~pl.pid.isin(new.pid)]
    new = catalog.fill_physical(pd.concat([pl, new], ignore_index=True))
    new = new.sort_values(["tic", "period"]).reset_index(drop=True)
    tmp = RESULTS / "planets.csv.tmp"
    new.to_csv(tmp, index=False)
    import os
    os.replace(tmp, RESULTS / "planets.csv")  # atomic: running jobs read this file
    k22 = new[new.source == ("K22-second" if second else "K22-events")]
    k22[["pid", "tic", "pl_name", "disp", "period", "rp_re", "tmag", "benchmark"]].to_csv(
        RESULTS / ("sample_k22second.csv" if second else "sample_k22extra.csv"), index=False)
    print(k22[["pid", "period", "t0", "depth_ppm", "rp_re", "rs", "ms", "tmag"]].to_string(index=False))
