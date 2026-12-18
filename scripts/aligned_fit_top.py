"""What does the aligned massless-moon fit use? Per epoch: the aligned light curve (binned), the best planet-only and
planet+moon models of that detect run, and the moon's own contribution. Usage: aligned_fit_plot.py PID"""
import sys
import warnings
from pathlib import Path

import numpy as np

warnings.filterwarnings("ignore")
if __name__ == "__main__":
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandoramoon as pandora
    from exomoons import report, search, vet
    from pandoramoon.search import model_flux
    report.style()
    pid = sys.argv[1]
    c = vet._context(pid)
    p, g, lcd, keep, row = c["p"], c["g"], c["lcd"], c["keep"], c["row"]
    t, sector, cad = lcd.time[keep], lcd.sector[keep], lcd.cadence_s[keep]
    priors, _, T0ref = search.planet_priors(p, g, t)
    lcp = pandora.prepare_lightcurve(t, lcd.flux[keep], t0=T0ref, period=g["P"], duration=g["T14"], priors=priors,
                                     **search.prep_kw_for(p, g, priors))
    lcp = dict(lcp, time=vet.align_transits(lcp["time"], c["trans"], row, g["T14"]))
    light = dict(priors, M_moon=pandora.Uniform(0.0, vet.LIGHT_MASS_FRACTION * priors["M_planet"].lo))
    like = search.planet_likelihood(lcp, cad, sector, g["P"])
    from exomoons.pandora_adapter import detect
    det = detect(like, light, recall=0.95, threads=1)
    bm, bp = det["best"]["moon"], det["best"]["planet"]
    fm, fp = model_flux(like, bm), model_flux(like, bp)
    bm0 = dict(bm, r_moon=0.0)
    fm_planet_part = model_flux(like, bm0)
    tt = search.pandora_cadence_times(like) if hasattr(search, "pandora_cadence_times") else lcp["time"]
    print(f"aligned massless detect: ln B {det['dlnz']:.1f}, candidate {det['candidate']}; best moon: r_moon "
          f"{bm['r_moon']:.4f} R*, per {bm['per_moon']:.2f} d, i {bm['i_moon']:.0f}, Omega {bm['Omega_moon']:.0f}")
    jk = det["jackknife"]
    print("per-epoch dchi2:", dict(zip(jk["epochs"], [round(x, 1) for x in jk["dchi2_epochs"]])))
    T0, P = row["T0_lin"], row["P_lin"]
    ep = np.round((lcp["time"] - T0) / P).astype(int)
    dd = dict(zip(jk["epochs"], jk["dchi2_epochs"]))
    eps = sorted(np.unique(ep), key=lambda e: -dd.get(int(e), 0))[:12]
    n = len(eps)
    ncol = min(n, 6)
    nrow = int(np.ceil(n / ncol))
    fig, axs = plt.subplots(nrow, ncol, figsize=(2.7 * ncol, 2.5 * nrow), sharey=True, squeeze=False)
    axs = axs.ravel()
    for ax, e in zip(axs, eps):
        m = ep == e
        x = 24 * (lcp["time"][m] - (T0 + e * P))
        ax.plot(x, 1e6 * (lcp["flux"][m] - 1), ".", ms=2, color=report.GRID)
        o = np.argsort(x)
        ax.plot(x[o], 1e6 * (fp[m][o] - 1), "-", lw=1.2, color="#888888", label="planet only")
        ax.plot(x[o], 1e6 * (fm[m][o] - 1), "-", lw=1.2, color=report.BLUE, label="planet + moon")
        ax.plot(x[o], 1e6 * (fm[m][o] - fm_planet_part[m][o]), "-", lw=1.2, color=report.ORANGE, label="moon alone")
        ax.axvspan(-12 * vet.WING_EDGE * g["T14"], 12 * vet.WING_EDGE * g["T14"] * 1, color=report.ORANGE, alpha=0.06, lw=0)
        d = dict(zip(jk["epochs"], jk["dchi2_epochs"])).get(int(e), np.nan)
        sec_e = int(np.median(sector[np.abs(t - (T0 + e * P)) < 1.0])) if np.any(np.abs(t - (T0 + e * P)) < 1.0) else -1
        ax.set_title(f"Q{sec_e} e{e}: dchi2 {d:.0f}", fontsize=8)
    for ax in axs[n:]:
        ax.axis("off")
    axs[0].legend(fontsize=6, loc="lower left")
    fig.suptitle(f"{pid}: aligned light curve with the best planet-only and massless-moon fits (hours from aligned mid-transit)",
                 x=0.01, ha="left", fontsize=9, fontweight="bold")
    fig.tight_layout()
    out = Path(__file__).resolve().parent / "windows" / f"{search.safe_name(pid)}_aligned_fit_top.png"
    fig.savefig(out, dpi=110)
    print("saved", out)
