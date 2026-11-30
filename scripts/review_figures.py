"""By-eye review figures for screened signals of the current run: the search's detrended fit windows with Pandora's
best planet-only and planet+moon models (summary.json det_best), per transit, ordered by how much each transit adds
to the moon evidence (the search's jackknife), plus the stack of all transits and of the model difference.
Usage: review_figures.py PID [PID ...]   -> RESULTS/figures/review_<pid>.png"""
import json
import sys
import warnings

import numpy as np

warnings.filterwarnings("ignore")
N_SHOW = 8


def one(pid):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import pandoramoon as pandora
    from pandoramoon import search as pandora_search
    from exomoons import report, search, vet
    from exomoons import transit as tr
    report.style()
    c = vet._context(pid)
    p, g, lcd, keep, row, extra = c["p"], c["g"], c["lcd"], c["keep"], c["row"], c["extra"]
    t, flux, cad, sector = lcd.time[keep], lcd.flux[keep], lcd.cadence_s[keep], lcd.sector[keep]
    wide = vet.PLANET_EDGE in " | ".join(extra.get("det_warnings", []) or [])
    priors, _, T0ref = search.planet_priors(p, g, t, wide=False)
    lcp = pandora.prepare_lightcurve(t, flux, t0=T0ref, period=g["P"], duration=g["T14"], priors=priors,
                                     **search.prep_kw_for(p, g, priors))
    like = search.planet_likelihood(lcp, cad, sector, g["P"])
    best = extra["det_best"]
    tw, fw = lcp["time"], lcp["flux"]
    mods = {}
    for k in ("planet", "moon"):
        m = pandora_search.model_flux(like, best[k])
        if len(m) != len(tw):  # supersampled: average the sub-exposures
            m = m.reshape(len(tw), -1).mean(axis=1)
        mods[k] = m
    jk = extra.get("jackknife", {})
    dchi = dict(zip(jk.get("epochs", []), jk.get("dchi2_epochs", [])))
    ep = np.round((tw - T0ref) / g["P"]).astype(int)
    order = sorted(np.unique(ep), key=lambda e: -dchi.get(int(e), 0.0))[:N_SHOW]
    order = sorted(order)
    ncol = len(order) + 1
    fig, axs = plt.subplots(2, ncol, figsize=(2.3 * ncol + 1, 5.2), sharex="col",
                            gridspec_kw=dict(height_ratios=[2, 1]))
    axs = np.atleast_2d(axs)
    hw = float(lcp["settings"]["fit_halfwidth"]) * 24
    for j, e in enumerate(order):
        s = ep == e
        x = 24 * (tw[s] - (T0ref + e * g["P"]))
        a, b = axs[0, j], axs[1, j]
        a.plot(x, 1e6 * (fw[s] - 1), ".", ms=2.5, color=report.INK2, alpha=0.6)
        a.plot(x, 1e6 * (mods["moon"][s] - 1), color=report.BLUE, lw=1.2, label="planet + moon")
        a.plot(x, 1e6 * (mods["planet"][s] - 1), color=report.ORANGE, lw=1.0, ls="--", label="planet only")
        b.plot(x, 1e6 * (fw[s] - mods["planet"][s]), ".", ms=2.5, color=report.INK2, alpha=0.6)
        b.plot(x, 1e6 * (mods["moon"][s] - mods["planet"][s]), color=report.BLUE, lw=1.2)
        b.axhline(0, color=report.AXIS, lw=0.8)
        a.set_title(f"epoch {e}  Δχ² {dchi.get(int(e), np.nan):.0f}", fontsize=9)
        b.set_xlabel("hours")
        a.set_xlim(-hw, hw)
    # stack of every transit: data and models binned on the same grid
    x = 24 * tr.phase(tw, T0ref, g["P"])
    bins = np.linspace(-hw, hw, 81)
    idx = np.digitize(x, bins)
    xc = 0.5 * (bins[1:] + bins[:-1])

    def binned(y):
        return np.array([np.mean(y[idx == i]) if np.any(idx == i) else np.nan for i in range(1, len(bins))])
    a, b = axs[0, -1], axs[1, -1]
    a.plot(xc, 1e6 * (binned(fw) - 1), "o", ms=3, color=report.INK2)
    a.plot(xc, 1e6 * (binned(mods["moon"]) - 1), color=report.BLUE, lw=1.2, label="planet + moon")
    a.plot(xc, 1e6 * (binned(mods["planet"]) - 1), color=report.ORANGE, lw=1.0, ls="--", label="planet only")
    b.plot(xc, 1e6 * binned(fw - mods["planet"]), "o", ms=3, color=report.INK2)
    b.plot(xc, 1e6 * binned(mods["moon"] - mods["planet"]), color=report.BLUE, lw=1.2)
    b.axhline(0, color=report.AXIS, lw=0.8)
    a.set_title("all transits stacked", fontsize=9)
    a.legend(fontsize=7, frameon=False, loc="lower left")
    b.set_xlabel("hours from mid-transit")
    axs[0, 0].set_ylabel("flux − 1 [ppm]")
    axs[1, 0].set_ylabel("data − planet [ppm]")
    name = row.get("pl_name") if isinstance(row.get("pl_name"), str) else ""
    fig.suptitle(f"{pid} {name}  P = {g['P']:.2f} d, Rp = {row.get('rp_re', np.nan):.1f} R⊕, ln B = "
                 f"{row.get('dlnz', np.nan):.1f}{' (search fit at a planet prior edge)' if wide else ''}", fontsize=10)
    fig.tight_layout()
    report.FIG.mkdir(parents=True, exist_ok=True)
    out = report.FIG / f"review_{search.safe_name(pid)}.png"
    fig.savefig(out, dpi=130)
    plt.close(fig)
    pm = {k: {q: best[k].get(q) for q in ["R_star", "a_bary", "r_planet", "b_bary", "u1", "u2", "r_moon",
                                            "M_moon", "per_moon"]} for k in best}
    return str(out), pm


if __name__ == "__main__":
    from exomoons import search
    search._init()
    for pid in sys.argv[1:]:
        try:
            out, pm = one(pid)
            print(pid, out, json.dumps(pm, default=float)[:400], flush=True)
        except Exception as e:  # noqa: BLE001
            import traceback
            print(pid, "failed:", type(e).__name__, e, traceback.format_exc()[-800:], flush=True)
