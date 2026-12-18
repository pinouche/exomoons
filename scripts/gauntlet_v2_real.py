"""The v2 screening (src/exomoons/gauntlet2.py) on the real signals of a run.

Step consist: the consistency / static-bump test of the search fit for every analysed planet with ln B >= 3
(including those Pandora's epoch jackknife turned away) -> RESULTS/v2/real_consist.csv.
Step screen: one record per signal under either rule set: the run's screening record (candidates.csv) for its
signals, the quick checks (vet.vet_base) for signals that only v2 admits; then the v2 reruns (aligned_s, cap) and the
shared reruns the reference screening never ran (cancelled after an old-only rerun rejected), for every signal that is
not already rejected by a test both rule sets share (known planet-planet TTVs are not counted as such, so that the
v2 tests can be compared there) -> RESULTS/v2/real_records.csv with flags_old and flags_v2.

Usage: gauntlet_v2_real.py consist WORKERS
       gauntlet_v2_real.py screen WORKERS
       gauntlet_v2_real.py rescreen WORKERS   (after decisions_v2.json: the reruns the decisions still need)
"""
import json
import multiprocessing as mp
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")
SHARED = ["wide", "w3", "w6", "cosine", "sap", "seed3", "seed2", "gp", "depth", "wing"]
OLD_ONLY = ["aligned", "drop2", "drop1"]


def _consist(pid):
    from exomoons import gauntlet2 as g2
    from exomoons import search, vet
    t0 = time.time()
    try:
        search._init()
        c = vet._context(pid)
        out = dict(pid=pid, **g2.consist_part(c))
    except Exception as e:  # noqa: BLE001
        out = dict(pid=pid, cons_error=f"{type(e).__name__}: {e}")
    out["cons_minutes"] = (time.time() - t0) / 60
    return out


def input_hashes(records):
    from exomoons import search
    from exomoons.provenance import run_identity, digest
    base = run_identity("gauntlet_v2_real.py")
    return {pid: digest(base, (search.OUT / search.safe_name(pid) / "summary.json").read_text(), record)
            for pid, record in records.items()}


def consist(workers):
    from exomoons.config import RESULTS
    r = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False)
    ok = (r.status == "ok") & (r.dlnz >= 3) & r.moon_tests_skipped.isna()
    if "det_skipped" in r:
        ok &= r.det_skipped.isna()
    pids = r.loc[ok].sort_values("n_sectors", ascending=False).pid.tolist()
    outp = RESULTS / "v2" / "real_consist.csv"
    outp.parent.mkdir(exist_ok=True)
    by_pid = r[ok].set_index("pid",verify_integrity=True)
    hashes = input_hashes(by_pid.to_dict("index"))
    rows = []
    if outp.exists():
        old = pd.read_csv(outp)
        old = old[old.pid.map(hashes).eq(old.get("input_hash", ""))]
        rows = old[old.get("cons_error", pd.Series(index=old.index)).isna()].to_dict("records")
    done = {x["pid"] for x in rows}
    pids = [p for p in pids if p not in done]
    print(f"{len(pids)} planets with ln B >= 3 to test ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(_consist, p) for p in pids]
        for i, f in enumerate(as_completed(futs), 1):
            result = f.result()
            rows.append(dict(result, input_hash=hashes[result["pid"]]))
            rows[-1]["summary_hash"] = by_pid.loc[result["pid"]].get("summary_hash")
            if i % 25 == 0 or i == len(futs):
                pd.DataFrame(rows).to_csv(outp, index=False)
                print(f"{i}/{len(futs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    pd.DataFrame(rows).to_csv(outp, index=False)


def _final_shared(m):
    """rejecting flags of the record that the v2 parts still to run cannot change (TTV context excluded)"""
    from exomoons import gauntlet2 as g2
    from exomoons import vet
    rej, _ = g2.flags_v2(m)
    keep = []
    for x in rej:
        if x in vet.TTV_CONTEXT_FLAGS or x == g2.UNTESTABLE + "aligned moon not visible in enough transits besides the strongest":
            continue
        if x.startswith(("no moon transit once timing", "aligned moon evidence", "no moon of physical density",
                         "Pandora rerun aligned_s failed")):
            continue
        keep.append(x)
    return keep


def _screen(pid, m, need_base):
    from exomoons import gauntlet2 as g2
    from exomoons import search, vet
    from exomoons.rank import add_physical_bounds
    t0 = time.time()
    out = dict(pid=pid)
    try:
        if not need_base and _final_shared(m):  # already rejected for good: nothing to run
            out["ran"] = ""
            out["record"] = json.dumps(search._jsonable({k: val for k, val in m.items()
                                                         if not isinstance(val, (list, dict, np.ndarray))}), default=str)
            out["minutes"] = (time.time() - t0) / 60
            return out
        search._init()
        c = vet._context(pid)
        if need_base:
            v = vet.vet_base(pid, c)
            m.update({k: val for k, val in v.items() if k != "pid"})
            m["det_warnings_vet"] = v.get("det_warnings")
            m = add_physical_bounds(pd.DataFrame([m])).iloc[0].to_dict()
            m["pandora_checks"], m["pandora_cancelled"] = "run", ""
        ran = []
        if not _final_shared(m):
            # the shared reruns a first reject cancelled (cheapest decision first: their rejects are final under both
            # rule sets), then the v2 reruns for what is left
            gone = set(str(m.get("pandora_cancelled") or "").split(",")) - {""}
            for part in SHARED:
                have = pd.notna(m.get(f"dlnz_{part}")) and pd.notna(m.get(f"cand_{part}"))
                if have and part not in gone:
                    if vet.part_rejects(part, {k: m.get(k) for k in m if k.endswith(f"_{part}")}, gauntlet="v2"):
                        break
                    continue
                if part == "wide" and vet.PLANET_EDGE not in str(m.get("det_warnings_vet") or ""):
                    continue
                r = vet.vet_pandora_part(pid, part, c)
                m.update(r)
                gone.discard(part)
                ran.append(part)
                if vet.part_rejects(part, r, gauntlet="v2"):
                    break
            m["pandora_cancelled"] = ",".join(sorted(gone))
            if not _final_shared(m):
                for part in ["aligned_s", "cap"]:
                    if g2.part_enabled(part) and (part in gone or not np.isfinite(g2._num(m.get(f"dlnz_{part}")))):
                        gone.discard(part)
                        m["pandora_cancelled"] = ",".join(sorted(gone))
                        m.pop("error_"+part,None)
                        m.update(g2.run_part(part, c))
                        ran.append(part)
        out["ran"] = ",".join(ran)
        out["record"] = json.dumps(search._jsonable({k: val for k, val in m.items()
                                                     if not isinstance(val, (list, dict, np.ndarray))}), default=str)
    except Exception as e:  # noqa: BLE001
        import traceback
        out.update(error=f"{type(e).__name__}: {e}", traceback=traceback.format_exc()[-1500:])
    out["minutes"] = (time.time() - t0) / 60
    return out


def _needs(m):
    """a record that still survives the v2 rules with reruns left to run (a shared rerun cancelled, or the v2 reruns
    not run)"""
    from exomoons import gauntlet2 as g2
    if g2.flags_v2(m)[0]:
        return False
    gone = set(str(m.get("pandora_cancelled") or "").split(",")) - {""}
    missing = [p for p in SHARED if p in gone or (pd.isna(m.get(f"dlnz_{p}")) and pd.isna(m.get(f"cand_{p}")))]
    missing = [p for p in missing if p != "wide" or vet_edge(m)]
    v2 = [p for p in ["aligned_s", "cap"] if g2.part_enabled(p) and pd.isna(m.get(f"dlnz_{p}"))]
    return bool(missing or v2)


def vet_edge(m):
    from exomoons import vet
    return vet.PLANET_EDGE in str(m.get("det_warnings_vet") or "")


def screen(workers, again=False):
    from exomoons import gauntlet2 as g2
    from exomoons import vet
    from exomoons.config import RESULTS
    cons = pd.read_csv(RESULTS / "v2" / "real_consist.csv").set_index("pid")
    cand = pd.read_csv(RESULTS / "candidates.csv", low_memory=False).set_index("pid", drop=False)
    ranked = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False).set_index("pid", drop=False)
    recs = {}
    conf = g2.confirmed_pids()  # confirmed planets only
    for pid in sorted((set(cand.index) | set(cons.index)) & conf):
        base = cand.loc[pid].to_dict() if pid in cand.index else ranked.loc[pid].to_dict()
        if pid in cons.index:
            if "summary_hash" in base and cons.loc[pid].get("summary_hash") != base["summary_hash"]:
                raise ValueError(f"Recompute consistency for {pid}")
            base.update({k: v for k, v in cons.loc[pid].to_dict().items() if pd.notna(v)})
        base["sig_pandora_old"] = bool(base.get("sig_pandora")) if pid in cand.index else False
        new = g2.sig_pandora_v2(base)
        if not (pid in cand.index or new):
            continue
        recs[pid] = (base, pid not in cand.index or not vet._yes(base.get("sig_pandora")))
    outp = RESULTS / "v2" / "real_records.csv"
    hashes = input_hashes(recs)
    rows = []
    if outp.exists():
        old = pd.read_csv(outp)
        old = old[old.pid.map(hashes).eq(old.get("input_hash", ""))]
        rows = old[old.get("error", pd.Series(index=old.index)).isna()].to_dict("records")
    done = {x["pid"] for x in rows}
    todo = [(p, m, nb) for p, (m, nb) in recs.items() if p not in done]
    if again:
        # rescreen: start from each stored record (its reruns kept) and run what the current decisions still need -
        # signals a test now switched off had stopped before their remaining reruns
        stored = {x["pid"]: x for x in rows}
        todo, keep = [], []
        for p, (m0, nb) in recs.items():
            if p not in stored:  # a signal only under the current decisions: screened from the start
                todo.append((p, m0, nb))
                continue
            m = json.loads(stored[p]["record"])
            if _final_shared(m) or not _needs(m):
                keep.append(stored[p])
            else:
                todo.append((p, m, False))
        rows = keep
    print(f"{len(recs)} signals under either rule set; {len(todo)} to screen", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(_screen, p, m, nb) for p, m, nb in todo]
        for i, f in enumerate(as_completed(futs), 1):
            result = f.result()
            rows.append(dict(result, input_hash=hashes[result["pid"]]))
            if i % 10 == 0 or i == len(futs):
                pd.DataFrame(rows).to_csv(outp, index=False)
                print(f"{i}/{len(futs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    pd.DataFrame(rows).to_csv(outp, index=False)


if __name__ == "__main__":
    if sys.argv[1] == "rescreen":
        screen(int(sys.argv[2]), again=True)
    else:
        {"consist": consist, "screen": screen}[sys.argv[1]](int(sys.argv[2]))
