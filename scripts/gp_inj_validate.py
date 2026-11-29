"""How many real (injected) moons that Pandora recovered survive the GP rerun? Rebuilds each injected light curve
from injections_giants.csv (same seed) and runs vet._gp_detect on it."""
import json
import multiprocessing as mp
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def job(r):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import inject, search, vet
    from exomoons.physics import M_EARTH
    t0 = time.time()
    out = dict(pid=r["pid"], seed=int(r["seed"]), r_moon_re=r["r_moon_re"], a_frac=r["a_frac"], dlnz=r["dlnz"])
    try:
        search._init()
        s = json.loads((search.OUT / search.safe_name(r["pid"]) / "summary.json").read_text())["row"]
        g0 = {k[2:]: v for k, v in s.items() if k.startswith("g_")}
        factor, info = inject.moon_factor(g0, s["rs"], s["ms"], s["mp_used_me"] * M_EARTH, r["r_moon_re"], r["a_frac"],
                                          np.random.default_rng(int(r["seed"])))
        st = search.star_setup(int(s["tic"]), inject=factor)
        p = st["pl"][st["pl"].pid == r["pid"]].iloc[0]
        g, why = st["fits"][r["pid"]]
        keep, _ = search.planet_keep(r["pid"], st)
        out.update(vet._gp_detect(dict(p=p, g=g, lcd=st["lcd"], keep=keep)))
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"
    out["minutes"] = (time.time() - t0) / 60
    return out


if __name__ == "__main__":
    from exomoons.config import RESULTS
    n, workers = int(sys.argv[1]), int(sys.argv[2])
    d = pd.read_csv(RESULTS / "injections_giants.csv")
    rec = d[(d.r_moon_re > 0) & d.det_candidate.fillna(False).astype(bool)]
    pick = rec.groupby(["r_moon_re", "a_frac"], group_keys=False).apply(lambda x: x.sample(min(len(x), 2), random_state=3))
    pick = pick.sample(min(n, len(pick)), random_state=3)
    rows = []
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        for f in as_completed([ex.submit(job, r) for r in pick.to_dict("records")]):
            rows.append(f.result())
            print(rows[-1], flush=True)
    o = pd.DataFrame(rows)
    o.to_csv(RESULTS / "gp_test_injections.csv", index=False)
    keep = o.cand_gp.fillna(False).astype(bool) if "cand_gp" in o else pd.Series(False, index=o.index)
    print(f"GP rerun keeps {int(keep.sum())} of {len(o)} recovered injected moons; errors {o.get('error', pd.Series(dtype=str)).notna().sum()}")
    print(o.assign(keep=keep).groupby("r_moon_re").keep.agg(["mean", "size"]).to_string())
