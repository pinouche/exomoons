"""Run the stacked-timing check on every Pandora signal of the Kepler run, merge it into vetting_raw.csv and
re-apply the flags (rank.combine)."""
import multiprocessing as mp
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed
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
    from exomoons import rank
    from exomoons.config import RESULTS
    c = pd.read_csv(RESULTS / "candidates.csv", low_memory=False)
    pids = c.pid[c.sig_pandora.astype(bool)].tolist()
    rows = []
    with ProcessPoolExecutor(10, mp_context=mp.get_context("spawn")) as ex:
        for f in as_completed([ex.submit(job, p) for p in pids]):
            rows.append(f.result())
    s = pd.DataFrame(rows)
    s.to_csv(RESULTS / "vetting_stack_timing.csv", index=False)
    print(len(s), "signals;", int(s.get("stack_ttv_p", pd.Series(dtype=float)).notna().sum()), "with stacked timing;",
          int((s.get("stack_ttv_p", pd.Series(dtype=float)) < 0.01).sum()), "flagged; errors",
          int(s.get("stack_error", pd.Series(dtype=str)).notna().sum()))
    v = pd.read_csv(RESULTS / "vetting_raw.csv", low_memory=False)
    v = v.drop(columns=[k for k in s.columns if k != "pid" and k in v]).merge(s, on="pid", how="left")
    v.to_csv(RESULTS / "vetting_raw.csv", index=False)
    rank.combine(v=v)
