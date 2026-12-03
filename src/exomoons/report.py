"""Figures and summary tables."""
import json

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
import pandas as pd  # noqa: E402
from scipy.stats import chi2, norm  # noqa: E402

from . import search  # noqa: E402
from .config import MISSION, RESULTS, SECTORS  # noqa: E402

FIG = RESULTS / "figures"
INK, INK2, GRID, AXIS = "#191919", "#666666", "#e7e7e7", "#c2c2c2"
BLUE, ORANGE, AQUA, YELLOW = "#257de0", "#f47230", "#00b894", "#f2a600"
NEUTRAL = "#c2c2c2"


def style():
    plt.rcParams.update({
        "font.family": "sans-serif", "font.size": 9.5, "text.color": INK, "axes.labelcolor": INK2,
        "axes.edgecolor": AXIS, "xtick.color": INK2, "ytick.color": INK2, "axes.grid": True,
        "grid.color": GRID, "grid.linewidth": 0.6, "axes.spines.top": False, "axes.spines.right": False,
        "axes.titlesize": 10.5, "axes.titleweight": "bold", "axes.titlecolor": INK, "axes.titlelocation": "left",
        "legend.frameon": False, "legend.labelcolor": INK2, "figure.dpi": 150, "lines.linewidth": 1.5,
        "savefig.bbox": "tight", "savefig.facecolor": "white", "axes.axisbelow": True})


def fig_sample(df, cand):
    fig, ax = plt.subplots(figsize=(7, 4.6))
    ok = df.status == "ok"
    ax.scatter(df.loc[~ok, "period_cat"], df.loc[~ok, "rp_re"], s=7, c=NEUTRAL, lw=0,
               label=f"data, not searched ({(~ok).sum()})")
    ax.scatter(df.loc[ok, "period_cat"], df.loc[ok, "rp_re"], s=12, c=BLUE, lw=0,
               label=f"searched ({ok.sum()})")
    if len(cand):
        ax.scatter(cand.period_cat, cand.rp_re, s=60, facecolors="none", edgecolors=ORANGE, lw=1.6,
                   label=f"signal in at least one test ({len(cand)})")
    ax.set_xscale("log")
    ax.set_yscale("log")
    ax.set_xlabel("Orbital period [days]")
    ax.set_ylabel("Planet radius [Earth radii]")
    ax.set_title({"tess": f"Planets with TESS data in sectors {SECTORS[0]}-{SECTORS[-1]}",
                  "corot": "CoRoT planets and candidates with long-run data (LRa01-06, LRc01-08)"}.get(
                     MISSION, f"Kepler planets and candidates, quarters {SECTORS[0]}-{SECTORS[-1]}"))
    ax.legend(loc="lower right", fontsize=8.5)
    fig.savefig(FIG / "sample.png")
    plt.close(fig)


def fig_nulls(df, cal):
    ok = df.status == "ok"
    fig, axs = plt.subplots(1, 3, figsize=(11, 3.3))
    d = df.loc[ok, "dlnz"].dropna().clip(-6, 25)
    axs[0].hist(d, bins=np.arange(-6, 25.5, 0.5), color=BLUE, rwidth=0.85)
    axs[0].axvline(3, color=INK2, lw=1, ls="--")
    axs[0].text(3.3, axs[0].get_ylim()[1] * 0.9, "threshold 3", color=INK2, fontsize=8.5)
    axs[0].set_yscale("log")
    axs[0].set_xlabel("ln Bayes factor, planet+moon vs planet (clipped at 25)")
    axs[0].set_ylabel("Planets")
    axs[0].set_title("Pandora first look")
    z = df.loc[ok, "ose_z"].dropna()
    bins = np.arange(-4, 6.25, 0.25)
    axs[1].hist(z, bins=bins, color=BLUE, rwidth=0.85)
    xx = np.linspace(-4, 6, 200)
    axs[1].plot(xx, len(z) * 0.25 * norm.pdf(xx), color=ORANGE, lw=1.5)
    axs[1].text(1.6, len(z) * 0.25 * norm.pdf(0) * 0.85, "N(0,1)", color=INK2, fontsize=8.5)
    axs[1].set_xlabel("Stacked moon-wing z (vs control windows)")
    axs[1].set_title("Stacking test")
    p = df.loc[ok & (df.n_good >= 3), "p_ttv_cal"].dropna()
    axs[2].hist(p, bins=np.linspace(0, 1, 21), color=BLUE, rwidth=0.85)
    axs[2].axhline(len(p) / 20, color=ORANGE, lw=1.5)
    axs[2].text(0.55, len(p) / 20 * 1.08, "uniform", color=INK2, fontsize=8.5)
    axs[2].set_xlabel(f"TTV p-value (errors x {np.sqrt(cal['c_ttv']):.2f})")
    axs[2].set_title("Timing test")
    fig.tight_layout()
    fig.savefig(FIG / "null_distributions.png")
    plt.close(fig)


def recovery_table(inj, cal):
    """Score injections with the search's own selection rules (rank.select).

    A channel counts for a target only if it stays silent on that target's no-moon control (the same
    pipeline on the real light curve); channels that already fire on the real data are left out (NaN).
    For Pandora, silent means ln B < 3: a control above 3 that only fails the jackknife (TOI-6454.01 in the
    full-archive run: ln B = 11.4) passes it once almost anything is added, which would count as recovering
    even 1 R_earth moons.
    """
    inj = inj[inj.status == "ok"].copy()
    n = inj.n_good
    p_ttv = chi2.sf(inj.chi2_ttv / cal["c_ttv"], n - 2)
    p_tdv = chi2.sf(inj.chi2_tdv / cal["c_tdv"], n - 1)
    def jackknife_pvalue(channel, dof):
        x = pd.Series(chi2.isf(inj[f"p_{channel}_jk"], dof), index=inj.index)
        if f"chi2_{channel}_jk" in inj:
            x = inj[f"chi2_{channel}_jk"].combine_first(x)
        return chi2.sf(x / cal[f"c_{channel}"], dof)

    p_ttv_jk = jackknife_pvalue("ttv", n - 3)
    p_tdv_jk = jackknife_pvalue("tdv", n - 2)
    sig = pd.DataFrame({
        "pandora": inj.det_candidate.fillna(False).astype(bool),
        "ttv": (n >= 4) & (p_ttv < 1e-3) & (p_ttv_jk < 1e-2),
        "tdv": (n >= 4) & (p_tdv < 1e-3) & (p_tdv_jk < 1e-2),
        "ose": ((inj.ose_n_ctrl >= 19) & (inj.ose_z >= 3) & (inj.ose_fap <= 1.5 / (inj.ose_n_ctrl + 1))).fillna(False),
    }, index=inj.index)
    loud = sig.assign(pandora=sig["pandora"] | (inj.dlnz > 3).fillna(False))
    base = loud[inj.r_moon_re == 0].groupby(inj.pid[inj.r_moon_re == 0]).any()
    for ch in sig:
        fired = inj.pid.map(base[ch]).fillna(True).astype(bool)  # no control -> channel unusable
        inj[f"rec_{ch}"] = sig[ch].where(~fired)
    inj["rec_timing"] = inj[["rec_ttv", "rec_tdv"]].max(axis=1, skipna=True)
    inj["rec_any"] = inj[["rec_pandora", "rec_ttv", "rec_tdv", "rec_ose"]].max(axis=1, skipna=True)
    inj["baseline_fired"] = inj.pid.map(base.apply(lambda r: ",".join(c for c in r.index if r[c]), axis=1))
    return inj[inj.r_moon_re > 0]


def fig_recovery(inj):
    counts = inj.groupby("a_frac").size()
    fracs = sorted(counts[counts >= 30].index)  # orbits with too few allowed injections are left out
    fig, axs = plt.subplots(1, len(fracs), figsize=(3.6 * len(fracs), 3.4), sharey=True)
    axs = np.atleast_1d(axs)
    # a test is only scored on targets where its no-moon control is quiet, so Pandora's line can sit above "Any test"
    n_all, n_pan = inj.pid.nunique(), inj.loc[inj.rec_pandora.notna(), "pid"].nunique()
    series = [("rec_pandora", "Pandora", BLUE), ("rec_timing", "TTV/TDV", ORANGE), ("rec_ose", "Stacking", AQUA),
              ("rec_any", "Any test", YELLOW)]
    for ax, f in zip(axs, fracs):
        s = inj[inj.a_frac == f].groupby("r_moon_re")
        ends = []
        for col, lab, c in series:
            m = s[col].mean()
            ax.plot(m.index, m.values, color=c, marker="o", ms=5, lw=1.6, label=lab,
                    zorder=3 if col == "rec_any" else 2)
            ends.append([m.values[-1], lab, m.index[-1]])
        # direct labels at the line ends, nudged apart so they never overlap
        ends.sort(key=lambda e: e[0])
        for i in range(1, len(ends)):
            ends[i][0] = max(ends[i][0], ends[i - 1][0] + 0.07)
        for y, lab, x in ends:
            ax.annotate(lab, (x, y), xytext=(6, 0), textcoords="offset points", color=INK2, fontsize=8,
                        va="center")
        ax.set_title(f"Moon at {f:g} Hill radii")
        ax.set_xlabel("Moon radius [Earth radii]")
        ax.set_ylim(-0.03, 1.05)
        ax.set_xlim(0.5, max(inj.r_moon_re) + 1.6)
    axs[0].set_ylabel("Fraction recovered")
    axs[0].legend(loc="upper left", fontsize=8)
    fig.tight_layout()
    if n_pan < n_all:
        fig.subplots_adjust(bottom=0.2)
        fig.text(0.01, 0.01, f"Each test is scored only on targets where it stays silent without a moon. Pandora: "
                 f"{n_pan} of {n_all} targets, so its line can lie above 'Any test'.", color=INK2, fontsize=8)
    fig.savefig(FIG / "injection_recovery.png")
    plt.close(fig)


def fig_end_to_end(sc):
    """End-to-end completeness (scripts/kepler_e2e_summary.py -> e2e_scored.csv): the share of injected moons that
    give a signal, pass the whole screening, and also show their own transits beside the planet's, against moon
    radius, one panel per orbit (Hill fraction)."""
    fracs = sorted(sc.a_frac.unique())
    fig, axs = plt.subplots(1, len(fracs), figsize=(3.6 * len(fracs), 3.5), sharey=True)
    axs = np.atleast_1d(axs)
    series = [("signal", "Signal", NEUTRAL), ("survives_now", "Passes screening", BLUE),
              ("strong_now", "Moon seen beside planet", ORANGE)]
    for ax, f in zip(axs, fracs):
        g = sc[sc.a_frac == f].groupby("r_moon_re")
        n = g.size()
        ends = []
        for col, lab, c in series:
            m = g[col].mean()
            ax.plot(m.index, m.values, color=c, marker="o", ms=5, lw=1.8 if col != "signal" else 1.4, label=lab)
            ends.append([m.values[-1], lab, m.index[-1]])
        ends.sort(key=lambda e: e[0])
        for i in range(1, len(ends)):
            ends[i][0] = max(ends[i][0], ends[i - 1][0] + 0.07)
        for y, lab, x in ends:
            ax.annotate(lab, (x, y), xytext=(6, 0), textcoords="offset points", color=INK2, fontsize=8, va="center")
        for x, k in n.items():
            ax.annotate(f"n={k}", (x, -0.02), ha="center", va="top", fontsize=7, color=INK2,
                        xytext=(0, -2), textcoords="offset points")
        ax.set_title(f"Moon at {f:g} Hill radii")
        ax.set_xlabel("Moon radius [Earth radii]")
        ax.set_ylim(-0.1, 1.05)
        ax.set_xlim(0.5, sc.r_moon_re.max() + 2.6)
    axs[0].set_ylabel("Share of injected moons")
    axs[0].legend(loc="upper left", fontsize=8)
    name = {"tess": "TESS", "corot": "CoRoT"}.get(MISSION, "Kepler")
    fig.suptitle(f"{name} end-to-end completeness: {len(sc)} moons injected into {sc.pid.nunique()} real light curves",
                 x=0.01, ha="left", fontsize=10.5, fontweight="bold", color=INK)
    fig.tight_layout()
    fig.savefig(FIG / "end_to_end_completeness.png")
    plt.close(fig)


def fig_funnel(stages, title, fname):
    """Horizontal bars: how many signals remain after each screening stage (stages: list of (label, count))."""
    fig, ax = plt.subplots(figsize=(7, 0.42 * len(stages) + 0.8))
    labels, counts = [s[0] for s in stages], [s[1] for s in stages]
    y = np.arange(len(stages))[::-1]
    ax.barh(y, counts, color=[BLUE] * (len(stages) - 1) + [ORANGE], height=0.62)
    for yi, c in zip(y, counts):
        ax.annotate(f"{c}", (max(0.82, c), yi), xytext=(4, 0), textcoords="offset points", va="center",
                    fontsize=8.5, color=INK)
    ax.set_yticks(y, labels, fontsize=8.5)
    ax.set_xscale("log")
    ax.set_xlim(0.8, max(counts) * 2.2)
    ax.grid(axis="y", visible=False)
    ax.set_xlabel("Signals remaining (log scale)")
    ax.set_title(title)
    fig.savefig(FIG / fname)
    plt.close(fig)


def fig_candidate(pid):
    d = search.OUT / search.safe_name(pid)
    row = json.loads((d / "summary.json").read_text())["row"]
    tr = pd.read_csv(d / "transits.csv")
    g = tr[tr.good]
    fig, axs = plt.subplots(1, 4, figsize=(15, 3.3))
    if len(g) >= 2 and "T0_lin" in row:
        oc = 1440 * (g.Tc - (row["T0_lin"] + g.epoch * row["P_lin"]))
        axs[0].errorbar(g.epoch, oc, 1440 * g.Tc_err, fmt="o", ms=5, color=BLUE, ecolor=BLUE, elinewidth=1)
        axs[0].axhline(0, color=AXIS, lw=1)
    if len(g) >= 2:
        for ax, col, err, scale in [(axs[1], "s", "s_err", 1.0), (axs[2], "delta", "delta_err", 1e6)]:
            ax.errorbar(g.epoch, scale * g[col], scale * g[err], fmt="o", ms=5, color=BLUE, ecolor=BLUE,
                        elinewidth=1)
            ax.axhline(scale * np.median(g[col]), color=AXIS, lw=1)
    for ax, ylab, title in [(axs[0], "O - C [minutes]", "Transit timing"),
                            (axs[1], "Duration / template duration", "Transit duration"),
                            (axs[2], "Depth [ppm]", "Transit depth")]:
        ax.set_xlabel("Epoch")
        ax.set_ylabel(ylab)
        ax.set_title(title)
    if (d / "ose.npz").exists():
        z = np.load(d / "ose.npz")
        x, r, e = z["profile_x"] * 24, 1e6 * z["profile_r"], 1e6 * z["profile_err"]
        axs[3].errorbar(x, r, e, fmt="o", ms=3.5, color=BLUE, ecolor=BLUE, elinewidth=0.8)
        hd = 12 * row["g_T14"]
        axs[3].axvspan(-hd, hd, color=GRID, alpha=0.6, lw=0)
        axs[3].set_ylim(np.nanpercentile(r, 2) - 3 * np.nanmedian(e), np.nanpercentile(r[np.abs(x) > hd], 99)
                        + 3 * np.nanmedian(e))
        axs[3].text(0, axs[3].get_ylim()[0], "planet transit", ha="center", va="bottom", color=INK2, fontsize=8)
        axs[3].set_xlabel("Hours from planet mid-transit")
        axs[3].set_ylabel("Stacked flux - 1 [ppm]")
    else:
        axs[3].axis("off")
        axs[3].text(0.0, 0.6, "Stacking test not applicable:\nthe Hill-stable zone lies within\n~1.5 Roche radii of the planet",
                    color=INK2, fontsize=9, transform=axs[3].transAxes, va="center")
    axs[3].set_title("Stacked flux around transits")
    name = row.get("pl_name") if isinstance(row.get("pl_name"), str) and row.get("pl_name") else None
    label = f"{name} ({pid}, TIC {row['tic']})" if name and name != pid else f"{pid} (TIC {row['tic']})"
    fig.suptitle(label, x=0.01, ha="left", fontweight="bold", color=INK)
    fig.tight_layout()
    fig.savefig(FIG / f"candidate_{search.safe_name(pid)}.png")
    plt.close(fig)


def run(pids=None):
    """pids: planets to draw diagnostic figures for (default: none beyond the survivors)."""
    style()
    FIG.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(RESULTS / "search_results_ranked.csv")
    cal = json.loads((RESULTS / "calibration.json").read_text())
    cand = pd.read_csv(RESULTS / "candidates.csv") if (RESULTS / "candidates.csv").exists() else df.iloc[:0]
    fig_sample(df, cand)
    fig_nulls(df, cal)
    if (RESULTS / "injections.csv").exists():
        inj = recovery_table(pd.read_csv(RESULTS / "injections.csv"), cal)
        inj.to_csv(RESULTS / "injections_scored.csv", index=False)
        fig_recovery(inj)
    show = list(pids or []) + [p for p in cand.loc[cand["survives"], "pid"] if p not in (pids or [])]
    for pid in show:
        try:
            fig_candidate(pid)
        except (OSError, KeyError, ValueError) as e:
            print(f"figure for {pid} failed: {e}")


if __name__ == "__main__":
    run()
