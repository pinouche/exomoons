"""Fresh-host pilot. Run from the repository root with the project Python."""

import os

for var in (
    "NUMBA_NUM_THREADS",
    "OPENBLAS_NUM_THREADS",
    "OMP_NUM_THREADS",
    "VECLIB_MAXIMUM_THREADS",
    "MKL_NUM_THREADS",
):
    os.environ[var] = "1"
os.environ["EXOMOONS_RUN"] = "kepler2_rerun"
os.environ["EXOMOONS_V2_DIFF"] = "0"
import json
from concurrent.futures import ProcessPoolExecutor, as_completed
import pandas as pd
from gauntlet_v2_e2e import job as inject_job, clean_hosts
from gauntlet_v2_controls import job as control_job
from gauntlet_v2_validate import development_hosts, code_version
from planet_only_fpr import placements
from exomoons import search, inject, gauntlet2 as g2
from exomoons.config import RESULTS
from exomoons.physics import M_EARTH, R_EARTH, R_SUN

out = RESULTS / "v2/paired_large"


def protocol():
    ranked = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    excluded = set(development_hosts(ranked))
    excluded.update(
        pd.DataFrame(
            json.loads((RESULTS / "v2/holdout/protocol.json").read_text())["plan"]
        ).tic
    )
    eligible = ranked[
        clean_hosts(ranked)
        & ~ranked.tic.isin(excluded)
        & ranked.pid.isin(g2.confirmed_pids())
        & ranked.rp_re.gt(4)
    ].set_index("pid")
    trials = []
    for i, pid in enumerate(["KOI-375.01", "KOI-3901.01", "KOI-881.02", "KOI-1888.01"]):
        row = eligible.loc[pid]
        saved = json.loads(
            (search.OUT / search.safe_name(pid) / "summary.json").read_text()
        )["row"]
        fit = {k[2:]: v for k, v in saved.items() if k.startswith("g_")}
        rp = fit["k"] * row.rs * R_SUN
        hill = inject.hill_radius(fit, row.ms, saved["mp_used_me"] * M_EARTH)
        ctx = {k: None if pd.isna(row[k]) else row[k] for k in ("ecc_cat", "ttv_flag")}
        for j, (radius, frac) in enumerate([(2, 0.25), (3, 0.45)]):
            if radius * R_EARTH <= 0.7 * rp and frac * hill >= 2.5 * rp:
                trials.append(
                    ["moon", [pid, radius, frac, 731000 + i * 10 + j, ctx, True]]
                )
        for _, shift, seed in placements({pid: fit["P"]}, 2, 731):
            for mode in ("constant", "transit"):
                trials.append(["control", [pid, shift, seed, mode, ctx]])
    return dict(
        code=code_version(),
        switches=g2.ON,
        trials=trials,
        endpoint="Both batteries at ln B >= 3 for Pandora. Report empirical null rates and compare at common zero observed null passes using conservative score thresholds. Orbit diagnostic: fitted period within 10 percent of injected period (strict, alias-sensitive).",
    )


def main():
    out.mkdir(parents=True, exist_ok=True)
    plan = protocol()
    path = out / "protocol.json"
    if path.exists():
        if json.loads(path.read_text()) != plan:
            raise ValueError("Current settings differ from the frozen pilot protocol")
    else:
        path.write_text(json.dumps(plan, indent=2))
    with ProcessPoolExecutor(6) as pool:
        futures = {}
        for i, (kind, args) in enumerate(plan["trials"]):
            dest = out / f"trial_{i:03}.json"
            if dest.exists() and json.loads(dest.read_text())["stage"] != "error":
                continue
            future = pool.submit(inject_job if kind == "moon" else control_job, args)
            futures[future] = dest
        for future in as_completed(futures):
            dest = futures[future]
            row = future.result()
            tmp = dest.with_suffix(".tmp")
            tmp.write_text(json.dumps(row, default=str))
            tmp.replace(dest)
            print(
                dest.name,
                row.get("pid"),
                row.get("stage"),
                row.get("why", ""),
                flush=True,
            )


if __name__ == "__main__":
    main()
