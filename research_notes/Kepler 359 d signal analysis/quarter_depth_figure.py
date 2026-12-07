"""Plot the measured epoch depths using the quarter-coverage replay output."""

from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
data = pd.read_json(HERE / "fixed_shape_depths.json")
q4 = data.sector.eq(4)
fig, ax = plt.subplots(figsize=(8, 4.1), layout="constrained")
for mask, color, label in [
    (~q4, "#216b9b", "Later Kepler quarters"),
    (q4, "#c75124", "Quarter 4"),
]:
    d = data[mask]
    ax.errorbar(
        d.epoch,
        d.depth_ppm,
        yerr=d.error_ppm,
        fmt="o",
        ms=5,
        color=color,
        capsize=3,
        label=label,
        zorder=3,
    )
    weights = 1 / d.error_ppm**2
    mean = np.average(d.depth_ppm, weights=weights)
    err = 1 / np.sqrt(weights.sum())
    limits = (d.epoch.min() - 0.4, d.epoch.max() + 0.4)
    ax.fill_between(limits, mean - err, mean + err, color=color, alpha=0.16, zorder=1)
    ax.hlines(mean, *limits, color=color, linewidth=1.5, zorder=2)
ax.axhline(0, color="0.5", linewidth=1, linestyle="--")
ax.set(
    title="Kepler-359 d has shallow or absent transits in Quarter 4",
    xlabel="Transit epoch in the fitted ephemeris",
    ylabel="Fixed-shape transit depth (ppm)",
)
ax.legend(frameon=False, loc="upper left")
ax.spines[["top", "right"]].set_visible(False)
fig.savefig(HERE / "quarter_depths.png", dpi=180)
