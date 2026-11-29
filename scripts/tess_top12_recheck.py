"""The 12 strongest TESS signals of the shortlist, rechecked after the Pandora review: the GP rerun (new) and the
aligned and outside-the-transit tests with fit windows sized by the star's own mass. Writes
results_all/top12_recheck.csv."""
import multiprocessing as mp
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import pandas as pd

warnings.filterwarnings("ignore")
TOP12 = ["TOI-1130.01", "TOI-3410.01", "TOI-4492.01", "TOI-7608.01", "TOI-7107.01", "TOI-1874.01", "TOI-1136.01",
         "TOI-282.03", "TOI-7890.01", "TOI-7520.01", "TOI-6293.01", "TOI-1985.01"]


def job(pid, part):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import vet
    t0 = time.time()
    try:
        r = vet.vet_pandora_part(pid, part)
    except Exception as e:  # noqa: BLE001
        r = {f"error_{part}": f"{type(e).__name__}: {e}"}
    return dict(pid=pid, part=part, minutes=(time.time() - t0) / 60, **r)


if __name__ == "__main__":
    from exomoons.config import RESULTS
    rows = []
    with ProcessPoolExecutor(6, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, p, part) for part in ["gp", "aligned", "wing"] for p in TOP12]
        for f in as_completed(futs):
            r = f.result()
            rows.append(r)
            pd.DataFrame(rows).to_csv(RESULTS / "top12_recheck.csv", index=False)
            print({k: (round(v, 2) if isinstance(v, float) else v) for k, v in r.items()}, flush=True)
    print("done", flush=True)
