"""Find individual transit events in Kepler light curves (for long-period planets that are not KOIs): biweight
detrending, then a box search over durations of 3-36 h; events above SNR 10 that are well separated are listed with
time [BKJD], depth and duration. Usage: find_single_events.py KIC [KIC ...]"""
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")


def events(t, f, durs_h=(3, 5, 8, 12, 18, 24, 36), snr_min=10.0):
    from wotan import flatten
    flat = flatten(t, f, method="biweight", window_length=2.5, break_tolerance=0.5)
    ok = np.isfinite(flat)
    t, y = t[ok], flat[ok] - 1
    mad = 1.4826 * np.median(np.abs(y - np.median(y)))
    found = []
    for D in durs_h:
        d = D / 24
        grid = np.arange(t.min(), t.max(), d / 6)
        idx_lo = np.searchsorted(t, grid - d / 2)
        idx_hi = np.searchsorted(t, grid + d / 2)
        cs = np.concatenate([[0], np.cumsum(y)])
        n = idx_hi - idx_lo
        good = n >= max(4, int(0.6 * d / (29.4 / 1440)))
        mean = np.where(good, (cs[idx_hi] - cs[idx_lo]) / np.maximum(n, 1), 0)
        snr = -mean / (mad / np.sqrt(np.maximum(n, 1)))
        for i in np.where(good & (snr > snr_min))[0]:
            found.append((snr[i], grid[i], -mean[i], D))
    found.sort(reverse=True)
    keep = []
    for s, tc, dep, D in found:
        if all(abs(tc - k[1]) > max(1.0, k[3] / 24) for k in keep):
            keep.append((s, tc, dep, D))
    return sorted(keep, key=lambda k: k[1]), mad


if __name__ == "__main__":
    from exomoons import lc
    from exomoons.config import BKJD0, BTJD0
    man = lc.load_manifest()
    for kic in [int(x) for x in sys.argv[1:]]:
        d = lc.load(kic, man)
        if d is None:
            print(kic, "no data")
            continue
        ev, mad = events(d.time, d.flux)
        print(f"KIC {kic}: {len(d.time)} points, noise {1e6 * mad:.0f} ppm per 29.4 min; {len(ev)} events")
        for s, tc, dep, D in ev:
            q = int(np.median(d.sector[np.abs(d.time - tc) < 1])) if np.any(np.abs(d.time - tc) < 1) else -1
            print(f"   BKJD {tc + BTJD0 - BKJD0:9.3f}  Q{q:2d}  depth {1e6 * dep:6.0f} ppm  duration ~{D:2d} h  SNR {s:5.1f}")
