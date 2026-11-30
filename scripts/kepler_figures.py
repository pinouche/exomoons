"""Overview figures of the Kepler run (results_kepler/figures): the searched sample, the screening funnel, the
end-to-end completeness and one diagnostic figure per surviving signal. Usage: kepler_figures.py"""
import warnings

import pandas as pd

warnings.filterwarnings("ignore")

# screening stages in the order they act; a signal is counted at the first stage that rejects it
STAGES = [
    ("Quick checks (centroid, background, physical limits, context)",
     ("shift in wing", "background feature", "TTVs too large", "TDVs too large", "stacked dip too deep",
      "transit edges", "known companion", "known TTV planet", "no room", "SPOC 2-min", "full-frame")),
    ("Depths no moon explains", ("deeper than a moon", "shallower than the planet", "anomalous depth",
                                 "missing or shallower", "depth steps")),
    ("Prior edges (wide-prior refit)", ("prior edge", "wider planet priors")),
    ("Aligned test (moon transit itself)", ("no moon transit once", "moon transit rests on one",
                                            "moon transit not testable")),
    ("Refits without the strongest transits", ("vanishes without", "too few transits to test")),
    ("Detrending, SAP flux and seeds", ("not robust to detrending",)),
    ("Simultaneous GP noise model", ("simultaneous GP",)),
    ("Other", ("",)),
]


def funnel(c):
    left = len(c)
    out = [("Signals in at least one test", left)]
    fl = c["flags"].fillna("")
    taken = pd.Series(False, index=c.index)
    for label, keys in STAGES:
        hit = ~taken & fl.ne("") & fl.apply(lambda s: any(k in s for k in keys))
        taken |= hit
        left -= int(hit.sum())
        if hit.sum():
            out.append((f"after: {label}", left))
    out.append(("Moon also seen beside the planet's transit", int((c.survives & c.strong.astype(bool)).sum())))
    return out


if __name__ == "__main__":
    from exomoons import report
    from exomoons.config import RESULTS
    report.style()
    report.FIG.mkdir(parents=True, exist_ok=True)
    df = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    c = pd.read_csv(RESULTS / "candidates.csv", low_memory=False)
    report.fig_sample(df, c)
    st = funnel(c)
    for s in st:
        print(f"{s[1]:5d}  {s[0]}")
    report.fig_funnel(st, f"Kepler screening: {len(c)} signals, {int(c.survives.sum())} pass every rejecting test",
                      "screening_funnel.png")
    if (RESULTS / "e2e_scored.csv").exists():
        report.fig_end_to_end(pd.read_csv(RESULTS / "e2e_scored.csv"))
    for pid in c.loc[c.survives, "pid"]:
        try:
            report.fig_candidate(pid)
        except (OSError, KeyError, ValueError) as e:
            print(f"figure for {pid} failed: {e}")
    print(sorted(p.name for p in report.FIG.glob("*.png")))
