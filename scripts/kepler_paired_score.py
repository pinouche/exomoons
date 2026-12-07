"""Summarize every scheduled placement, including controls with inadequate coverage."""

import json
from itertools import product

import numpy as np
import pandas as pd
from kepler_paired_large import out


def summarize():
    rows = []
    plan = json.loads((out / "protocol.json").read_text())
    for i, (kind, args) in enumerate(plan["trials"]):
        trial = json.loads((out / f"trial_{i:03}.json").read_text())
        if trial["stage"] not in ("screening", "detection"):
            raise ValueError(f"Unresolved trial {i}: {trial['stage']}")
        fit = json.loads(trial.get("det_best", "{}")).get("moon", {})
        truth = trial.get("per_moon_d", np.nan)
        period = fit.get("per_moon", np.nan)
        row = dict(
            trial=i,
            pid=args[0],
            kind=kind,
            mode=trial.get("mode", "moon"),
            moon_radius=trial.get("r_moon_re"),
            hill_fraction=trial.get("a_frac"),
            stage=trial["stage"],
            pandora_assessed=pd.notna(trial.get("dlnz")),
            lnB=trial.get("dlnz"),
            true_period=truth,
            fitted_period=period,
            period_match=bool(abs(period / truth - 1) <= 0.1),
            trigger_old=bool(trial.get("signal_old", trial.get("sig_pandora", False))),
            trigger_v2=bool(trial.get("signal_v2", trial.get("sig_pandora_v2", False))),
            pass_old=bool(trial.get("survives_old", False)),
            pass_v2=bool(trial.get("survives_v2", False)),
            flags_old=trial.get("flags_old"),
            flags_v2=trial.get("flags_v2"),
        )
        if kind == "control":
            other = any(trial.get(s, False) for s in ("sig_ttv", "sig_tdv", "sig_ose"))
            row["trigger_old"] |= other
            row["trigger_v2"] |= other
        if pd.notna(row["lnB"]) and row["lnB"] >= 3:
            diag = json.loads((out / f"prediction_{i:03}.json").read_text())
            row["template_cosine"] = diag.get("template_cosine")
            row["phase_offsets_better"] = diag.get("phase_offsets_better")
            row["aligned_free_depth_lnB"] = diag["aligned_free_depth_lnB"]
            row.update(
                {
                    f"withheld_gain_{j + 1}": x
                    for j, x in enumerate(diag.get("held_out_delta_chi2", []))
                }
            )
        rows.append(row)
    data = pd.DataFrame(rows)
    data.to_csv(out / "trials.csv", index=False)
    moons = data[data.kind == "moon"]
    controls = data[(data.kind == "control") & data.lnB.notna()]
    print(
        data.groupby(["kind", "pid"])[
            ["trigger_old", "trigger_v2", "pass_old", "pass_v2"]
        ].sum()
    )
    for arm in ("pass_old", "pass_v2"):
        host = moons.groupby("pid")[arm].mean().to_numpy()
        bootstrap = [np.mean(x) for x in product(host, repeat=len(host))]
        print(
            arm,
            "moon fraction",
            moons[arm].mean(),
            "host bootstrap 95%",
            np.quantile(bootstrap, [0.025, 0.975]),
            "null passes",
            controls[arm].sum(),
            "of",
            len(controls),
            "passes matching period",
            int((moons[arm] & moons.period_match).sum()),
        )


if __name__ == "__main__":
    summarize()
