"""Every transit window of one planet as Pandora sees it (first-pass detrended flux; points removed by the
sibling masks in grey), with the predicted transit times of the star's other known planets marked.
Usage: windows.py PID [halfwidth_days]. Saves scratchpad/windows/<pid>.png and prints, per epoch, the
siblings inside the window and whether their transit is fully masked."""
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
OUTDIR = Path(__file__).resolve().parent / "windows"

if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from exomoons import report, search, vet
    from exomoons import transit as tr
    report.style()
    pid = sys.argv[1]
    c = vet._context(pid)
    st, lcd, g, row, keep = c["st"], c["lcd"], c["g"], c["row"], c["keep"]
    t, f = lcd.time, st["flat0"]
    T0 = row.get("T0_lin") if np.isfinite(row.get("T0_lin", np.nan)) else g["T0"]
    P = row.get("P_lin") if np.isfinite(row.get("P_lin", np.nan)) else g["P"]
    T14 = g["T14"]
    hw = float(sys.argv[2]) if len(sys.argv) > 2 else max(float(row.get("moon_reach_d") or 0) * 1.2, 2 * T14)
    sibs = []
    for q in st["pl"].itertuples():
        if q.pid == pid:
            continue
        gq, wq = st["fits"][q.pid]
        if gq is not None and wq == "ok":
            sibs.append((q.pid, gq["T0"], gq["P"], gq["T14"], "fit"))
        else:
            sibs.append((q.pid, q.t0, q.period, st["durs"][q.pid], f"catalog ({wq})"))
    print(pid, "P", P, "T14 h", 24 * T14, "window +-", hw, "d; siblings:",
          [(s[0], round(s[2], 4), s[4]) for s in sibs], flush=True)
    eps = np.unique(np.round((t - T0) / P).astype(int))
    rows = []
    for e in eps:
        tc = T0 + e * P
        w = (np.abs(t - tc) < hw) & np.isfinite(f)
        if (np.abs(t[w] - tc) < 0.5 * T14).sum() < 5:
            continue
        rows.append((e, tc, w))
    n = len(rows)
    ncol = min(n, 6)
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(2.6 * ncol, 2.4 * nrow), sharey=True, squeeze=False)
    axs = axs.ravel()
    lo = np.nanpercentile(f[keep], 0.5) - 1
    for ax, (e, tc, w) in zip(axs, rows):
        x, y, k = t[w] - tc, f[w] - 1, keep[w]
        sec = int(np.median(lcd.sector[w]))
        ax.plot(24 * x[~k], 1e6 * y[~k], ".", ms=1.0, color="#bbbbbb", zorder=1)
        ax.plot(24 * x[k], 1e6 * y[k], ".", ms=1.0, color=report.GRID, zorder=1)
        bw = 30 / 1440
        b = np.arange(-hw, hw + bw, bw)
        idx = np.digitize(x[k], b)
        xb = np.array([x[k][idx == i].mean() for i in range(1, len(b)) if (idx == i).sum() > 2])
        yb = np.array([y[k][idx == i].mean() for i in range(1, len(b)) if (idx == i).sum() > 2])
        if len(xb):
            ax.plot(24 * xb, 1e6 * yb, "o", ms=2.2, color=report.BLUE, zorder=3)
        ax.axvspan(-12 * T14, 12 * T14, color=report.ORANGE, alpha=0.10, lw=0, zorder=0)
        notes = []
        for sp, sT0, sP, sT14, how in sibs:
            for m in range(int(np.floor((tc - hw - sT0) / sP)), int(np.ceil((tc + hw - sT0) / sP)) + 1):
                ts = sT0 + m * sP
                if abs(ts - tc) < hw:
                    ax.axvline(24 * (ts - tc), color="#c0392b", lw=1, zorder=2)
                    ax.text(24 * (ts - tc), 0.97, sp.split(".")[-1] if "." in sp else sp, color="#c0392b",
                            fontsize=6.5, transform=ax.get_xaxis_transform(), ha="center", va="top")
                    inw = np.abs(t - ts) < 0.5 * sT14
                    kept = int((inw & keep).sum())
                    notes.append(f"{sp} at {24 * (ts - tc):+.1f} h ({how}; {kept} kept pts inside its T14)")
        ax.set_title(f"S{sec} e{e}", fontsize=8)
        print(f"epoch {e:5d} S{sec:3d}: " + ("; ".join(notes) if notes else "no sibling in window"), flush=True)
    for ax in axs[n:]:
        ax.axis("off")
    axs[0].set_ylabel("Flux - 1 [ppm]")
    fig.suptitle(f"{pid}: transit windows (+-{24 * hw:.0f} h); grey = masked; red = sibling transit predicted",
                 x=0.01, ha="left", fontsize=9, fontweight="bold")
    fig.tight_layout()
    OUTDIR.mkdir(exist_ok=True)
    out = OUTDIR / f"{search.safe_name(pid)}.png"
    fig.savefig(out, dpi=110)
    print("saved", out)
