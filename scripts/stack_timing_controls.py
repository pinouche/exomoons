"""Calibration of the stacked-timing check: planets without any signal whose single transits are mostly too shallow
to time (n_good < n_epochs / 2, n_epochs >= 6), single-planet systems (no planet-planet TTVs expected)."""
import multiprocessing as mp
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
import numpy as np
import pandas as pd
warnings.filterwarnings("ignore")


def job(pid):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import vet
    try:
        return dict(pid=pid, **vet.stack_timing(vet._context(pid)))
    except Exception as e:  # noqa: BLE001
        return dict(pid=pid, stack_error=f"{type(e).__name__}: {e}")


if __name__ == "__main__":
    from exomoons.config import RESULTS
    r = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    ctrl = r[(r.status == "ok") & (r.n_channels == 0) & (r.n_epochs >= 6) & (r.n_good < 0.5 * r.n_epochs)
             & (r.n_planets_star == 1) & r.moon_tests_skipped.isna()]
    pids = ctrl.sample(min(120, len(ctrl)), random_state=1).pid.tolist()
    print(len(ctrl), "eligible controls;", len(pids), "run", flush=True)
    rows = []
    with ProcessPoolExecutor(10, mp_context=mp.get_context("spawn")) as ex:
        for f in as_completed([ex.submit(job, p) for p in pids]):
            rows.append(f.result())
    s = pd.DataFrame(rows)
    s.to_csv(RESULTS / "stack_timing_controls.csv", index=False)
    p = s.get("stack_ttv_p", pd.Series(dtype=float)).dropna()
    x = s.dropna(subset=["stack_ttv_chi2"]) if "stack_ttv_chi2" in s else s.iloc[:0]
    print(f"{len(p)} controls with stacked timing: p < 0.01 in {(p < 0.01).mean():.0%}, p < 0.001 in {(p < 0.001).mean():.0%}; "
          f"median chi2/dof {np.median(x.stack_ttv_chi2 / (x.n_stack_groups - 1)):.2f}")
