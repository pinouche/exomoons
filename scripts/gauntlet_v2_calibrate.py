"""Fit v2 noise and thresholds on confirmed clean-host development injections.

The 2nd/98th percentiles target 98% retention for each testable statistic on
the fitting sample. Use gauntlet_v2_validate.py to measure retention.

Usage: gauntlet_v2_calibrate.py -> RESULTS/v2/calibration_v2.json
"""
import hashlib
import json

import numpy as np
import pandas as pd
from scipy.optimize import minimize
from scipy.stats import chi2

from exomoons import gauntlet2 as g2
from exomoons.config import MISSION, RUN

CALIBRATION_KEYS = ("Z_REST_MIN", "P_GROUP_MIN", "P_EPOCH_MIN", "GROUP_SCALE", "BUMP_MAX",
                    "S2_EPOCH", "K_EPOCH", "S2_GROUP", "K_GROUP", "EXP_MIN_TERM", "E_MIN")


def strong_moons(d):
    return d.loc[d["stage"].ne("error") & d["dlnz"].ge(3)] if "dlnz" in d else d.iloc[:0]


def statistic_values(m, noise):
    """Values on their testable subsets, using the supplied noise fit."""
    cols = ("z_rest", "q_epoch", "dof_epoch", "q_group", "n_groups", "exp_rest", "exp_rest_group")
    ns = pd.DataFrame([g2.noise_stats(r, "cons", noise["S2_EPOCH"], noise["K_EPOCH"], noise["S2_GROUP"],
                                      noise["K_GROUP"]) for r in m.to_dict("records")],
                      index=m.index, columns=cols, dtype=float)
    has_epochs = m.get("cons_n_epochs", pd.Series(np.nan, index=m.index)).ge(1)
    rest = has_epochs & ns.exp_rest.ge(g2.E_MIN)
    group = has_epochs & ns.n_groups.ge(2) & ns.exp_rest_group.ge(g2.E_MIN)
    epoch = rest & ns.dof_epoch.ge(2)
    return pd.DataFrame({
        "z": ns.z_rest.where(rest),
        "group": np.where(group, chi2.sf(ns.q_group / noise.get("GROUP_SCALE", 1.0), ns.n_groups - 1), np.nan),
        "epoch": np.where(epoch, chi2.sf(ns.q_epoch, ns.dof_epoch - 1), np.nan),
        "bump": m.get("bump_ratio", pd.Series(np.nan, index=m.index)),
    }, index=m.index).replace([np.inf, -np.inf], np.nan)


def fit_calibration(d):
    m = strong_moons(d)
    if m.empty:
        raise ValueError("Calibration needs development injections with ln B >= 3.")
    noise = {}
    for level, col in [("EPOCH", "cons_epochs"), ("GROUP", "cons_groups")]:
        pairs = [p for s in m[col] if (p := g2._pairs(s)) is not None]
        if not pairs:
            raise ValueError(f"No {col} measurements for noise calibration.")
        o, e = (np.concatenate(values) for values in zip(*pairs))
        use = (e >= g2.EXP_MIN_TERM) & np.isfinite(e) & np.isfinite(o)
        o, e = o[use], e[use]
        if not len(e):
            raise ValueError(f"No testable {col} measurements for noise calibration.")

        def nll(p):
            v = 4 * p[0] * e + p[1] ** 2 * e ** 2
            return 0.5 * np.sum((o - e) ** 2 / v + np.log(v))

        fit = minimize(nll, [1.2, 0.05], bounds=[(0.3, 10), (0, 2)], method="L-BFGS-B")
        if not fit.success:
            raise ValueError(f"{level} noise calibration failed: {fit.message}")
        noise[f"S2_{level}"], noise[f"K_{level}"] = map(float, fit.x)

    values = statistic_values(m, noise)
    if values.z.notna().sum() == 0 or values.bump.notna().sum() == 0:
        raise ValueError("Calibration needs testable z and static-bump measurements.")
    return dict(Z_REST_MIN=float(values.z.quantile(.02)),
                P_GROUP_MIN=float(values.group.quantile(.02)) if values.group.count() else 1e-3,
                P_EPOCH_MIN=float(values.epoch.quantile(.02)) if values.epoch.count() else 0.0,
                GROUP_SCALE=1.0, BUMP_MAX=float(values.bump.quantile(.98)),
                **noise, EXP_MIN_TERM=g2.EXP_MIN_TERM, E_MIN=g2.E_MIN,
                n_injected=len(d), n_lnB3=len(m), hosts="confirmed clean development hosts",
                **{f"n_{key}_testable": int(values[key].count()) for key in values},
                rule="Fitting target of 98% retention per testable statistic on development injections")


def main():
    d = pd.read_csv(g2.V2_CALIBRATION.with_name("e2e_v2_detect.csv"))
    d = d[d.stage.ne("error") & d.pid.isin(g2.confirmed_pids())]
    if d.duplicated(["pid","seed","r_moon_re","a_frac"]).any():
        raise ValueError("Duplicate calibration injections")
    cal = fit_calibration(d)
    source = g2.V2_CALIBRATION.with_name("e2e_v2_detect.csv")
    cal.update(mission=MISSION, run=RUN, source_sha256=hashlib.sha256(source.read_bytes()).hexdigest())
    print(json.dumps(cal, indent=1))
    payload = json.dumps(cal, indent=1, allow_nan=False) + "\n"
    g2.V2_CALIBRATION.write_text(payload)
    print("Record calibration_sha256 in the matching decisions file:", hashlib.sha256(payload.encode()).hexdigest())


if __name__ == "__main__":
    main()
