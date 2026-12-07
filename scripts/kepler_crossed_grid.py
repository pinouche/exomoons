"""Complete the four pilot hosts' radius-by-separation grid at both original seeds."""

import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from itertools import product

from kepler_paired_large import inject_job, out, protocol
from kepler_paired_prediction import predict_injection
import pandas as pd

grid = out / "crossed_grid"


def save(path, value):
    tmp = path.with_suffix(".tmp")
    tmp.write_text(json.dumps(value, indent=2, default=str))
    tmp.replace(path)


def run_cell(args, previous):
    path = grid / f"{args[0]}_{args[3]}_{args[1]}_{args[2]}.json"
    if previous is not None:
        trial = json.loads((out / f"trial_{previous:03}.json").read_text())
    elif path.exists():
        trial = json.loads(path.read_text())
    else:
        trial = {}
    if trial.get("stage") not in {"screening", "detection"}:
        trial = inject_job(args)
        save(path, trial)
    if (trial["pid"], trial["r_moon_re"], trial["a_frac"], trial["seed"]) != tuple(
        args[:4]
    ):
        raise ValueError(f"Trial identity mismatch: {path}")
    if trial["stage"] not in {"screening", "detection"}:
        raise ValueError(f"{args}: {trial.get('why')}")
    diag = {}
    if trial.get("dlnz") is not None and trial["dlnz"] >= 3:
        diag_path = (
            out / f"prediction_{previous:03}.json"
            if previous is not None
            else path.with_suffix(".prediction.json")
        )
        if not diag_path.exists():
            save(diag_path, predict_injection(args, trial))
        diag = json.loads(diag_path.read_text())
    best = json.loads(trial.get("det_best", "{}")).get("moon", {})
    period = best.get("per_moon")
    truth = trial["per_moon_d"]
    return dict(
        pid=args[0],
        radius=args[1],
        hill_fraction=args[2],
        seed=args[3],
        reused=previous is not None,
        lnB=trial.get("dlnz"),
        trigger_old=trial["signal_old"],
        trigger_v2=trial["signal_v2"],
        pass_old=trial.get("survives_old", False),
        pass_v2=trial.get("survives_v2", False),
        true_period=truth,
        fitted_period=period,
        period_match=period is not None and abs(period / truth - 1) <= 0.1,
        flags_old=trial.get("flags_old"),
        flags_v2=trial.get("flags_v2"),
        injected_mass_earth=trial["M_moon_me"],
        template_cosine=diag.get("template_cosine"),
        phase_offsets_better=diag.get("phase_offsets_better"),
        aligned_free_depth_lnB=diag.get("aligned_free_depth_lnB"),
        prediction_status=diag.get("status"),
        **{
            f"withheld_gain_{i}": value
            for i, value in enumerate(diag.get("held_out_delta_chi2", []), 1)
        },
    )


def main():
    original = json.loads((out / "protocol.json").read_text())
    if protocol() != original:
        raise ValueError("Current pilot settings differ from frozen settings")
    grid.mkdir(exist_ok=True)
    cells = []
    for i, (kind, args) in enumerate(original["trials"]):
        if kind == "moon":
            for radius, frac in product((2, 3), (0.25, 0.45)):
                cells.append(
                    (
                        [args[0], radius, frac, *args[3:]],
                        i if [radius, frac] == args[1:3] else None,
                    )
                )
    plan = dict(
        code=original["code"],
        switches=original["switches"],
        cells=cells,
        endpoint=original["endpoint"],
        controls="Reuse original pilot controls",
    )
    frozen = grid / "protocol.json"
    if frozen.exists():
        if json.loads(frozen.read_text()) != json.loads(json.dumps(plan)):
            raise ValueError("Frozen grid differs")
    else:
        save(frozen, plan)
    rows = []
    with ProcessPoolExecutor(6) as pool:
        futures = [pool.submit(run_cell, *cell) for cell in cells]
        for future in as_completed(futures):
            row = future.result()
            rows.append(row)
            print(
                len(rows),
                row["pid"],
                row["radius"],
                row["hill_fraction"],
                row["pass_v2"],
                flush=True,
            )
    data = pd.DataFrame(rows).sort_values(["pid", "seed", "radius", "hill_fraction"])
    if (
        len(data) != 32
        or data.duplicated(["pid", "seed", "radius", "hill_fraction"]).any()
    ):
        raise ValueError("Incomplete grid")
    table = grid / "trials.csv"
    tmp = table.with_suffix(".tmp")
    data.to_csv(tmp, index=False)
    tmp.replace(table)


if __name__ == "__main__":
    main()
