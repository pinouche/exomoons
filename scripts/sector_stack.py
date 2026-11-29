"""Per-sector stacks of one planet's transit windows (kept points only, first-pass detrended flux), to show
depth changes and detrending bumps by sector. Usage: sector_stack.py PID [halfwidth_days]."""
import sys
import warnings
from pathlib import Path
import numpy as np
warnings.filterwarnings("ignore")
if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from exomoons import report, search, vet
    report.style()
    pid = sys.argv[1]
    c = vet._context(pid)
    st, lcd, g, row, keep = c["st"], c["lcd"], c["g"], c["row"], c["keep"]
    t, f, sec = lcd.time, st["flat0"], lcd.sector
    T0 = row.get("T0_lin") if np.isfinite(row.get("T0_lin", np.nan)) else g["T0"]
    P = row.get("P_lin") if np.isfinite(row.get("P_lin", np.nan)) else g["P"]
    T14 = g["T14"]
    hw = float(sys.argv[2]) if len(sys.argv) > 2 else max(float(row.get("moon_reach_d") or 0) * 1.2, 2 * T14)
    u = (t - T0 + 0.5 * P) % P - 0.5 * P
    m = keep & np.isfinite(f) & (np.abs(u) < hw)
    secs = [s for s in np.unique(sec[m]) if (np.abs(u[m & (sec == s)]) < 0.5 * T14).sum() > 10]
    n = len(secs)
    ncol = min(n, 8)
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(2.3 * ncol, 2.3 * nrow), sharey=True, squeeze=False)
    axs = axs.ravel()
    for ax, s in zip(axs, secs):
        k = m & (sec == s)
        cad = float(np.median(lcd.cadence_s[k])) / 86400
        bw = max(10 / 1440, T14 / 25, 1.01 * cad)
        b = np.arange(-hw, hw + bw, bw)
        nmin = 3 if cad < 5 / 1440 else 2
        idx = np.digitize(u[k], b)
        good = [i for i in range(1, len(b)) if (idx == i).sum() >= nmin]
        xb = np.array([u[k][idx == i].mean() for i in good])
        yb = np.array([f[k][idx == i].mean() - 1 for i in good])
        eb = np.array([f[k][idx == i].std() / np.sqrt((idx == i).sum()) for i in good])
        ax.errorbar(24 * xb, 1e6 * yb, 1e6 * eb, fmt="o", ms=2.2, color=report.BLUE, elinewidth=0.6)
        ax.axvspan(-12 * T14, 12 * T14, color=report.ORANGE, alpha=0.10, lw=0, zorder=0)
        ax.axhline(0, color="#999999", lw=0.6)
        nep = len(np.unique(np.round((t[k] - T0) / P)))
        inn = np.abs(u[k]) < 0.35 * T14
        ax.set_title(f"S{s} ({int(round(cad * 1440))} min): {nep} tr, depth {-1e6 * np.mean(f[k][inn] - 1):.0f}", fontsize=7.5)
    for ax in axs[n:]:
        ax.axis("off")
    axs[0].set_ylabel("Flux - 1 [ppm]")
    fig.suptitle(f"{pid}: transit windows stacked per sector (+-{24 * hw:.1f} h; shaded = planet transit)",
                 x=0.01, ha="left", fontsize=9, fontweight="bold")
    fig.tight_layout()
    out = Path(__file__).resolve().parent / "windows" / f"{search.safe_name(pid)}_sectors.png"
    fig.savefig(out, dpi=110)
    print("saved", out, n, "sectors")
