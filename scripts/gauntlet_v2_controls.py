"""Planet-only controls through both screening rule sets (current: vet.flags; v2: gauntlet2.flags_v2).

Each control is the planet's own best-fit transit, without a moon, placed at another orbital phase of the real light
curve (the real transits cut out), searched again from the first pass, and screened exactly as the v2 end-to-end
injections are (scripts/gauntlet_v2_e2e.py): quick checks, consistency / static bump, the rule sets' differing reruns,
then the shared reruns until one rejects. Modes (scripts/planet_only_fpr.py):
  constant  the transit at one depth, on the linear ephemeris
  transit   every fake transit copies the real transit of the same epoch: its O-C and duration stretch (where the
            per-transit fit is good) and its depth (shrunk toward the mean) - the planet's own timing and depth
            changes without a moon (the controls for the aligned tests and for known-TTV planets)
  moon:R:F  the constant fake plus a moon of R Earth radii at F Hill radii (inject.moon_factor, random orientation
            per placement): a real moon on this very star, away from its real transits - whether the screening
            would keep it (the true-positive check on noisy stars, where clean-host injections say little)
Usage: gauntlet_v2_controls.py OUT.csv MODE N_PER_TARGET WORKERS PID [PID ...]   (resumable; RESULTS/v2/OUT.csv)
"""
import os

# both rule sets are evaluated explicitly here: the search's own signal (rank.select) must stay the current rules'
# (EXOMOONS_GAUNTLET=v2 would make it the v2 one and lose the comparison); spawned workers inherit this
os.environ["EXOMOONS_GAUNTLET"] = "v1"
import json
import multiprocessing as mp
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def job(args, diagnostic=None):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import gauntlet2 as g2
    from exomoons import search, vet
    from exomoons import transit as tr
    from exomoons.config import RESULTS
    from exomoons.physics import M_EARTH
    from gauntlet_v2_e2e import DIFF_ONLY, _parts_run
    from kepler_end_to_end import physical_bounds, search_row, signals
    from planet_only_fpr import planet_factor, transit_matched
    pid, shift, seed, mode, ctx = args
    t0 = time.time()
    out = dict(pid=pid, shift_d=shift, seed=seed, mode=mode)
    try:
        search._init()
        c = vet._context(pid)
        p, g, lcd, row = c["p"], c["g"], c["lcd"], c["row"]
        half = float(row.get("fit_halfwidth_d") or 2 * g["T14"]) + g["T14"]
        real = np.abs(tr.phase(lcd.time, g["T0"], g["P"])) < half
        for tc in c["trans"].loc[c["trans"].good, "Tc"]:
            lo, hi = np.searchsorted(lcd.time, (tc - half, tc + half))
            real[lo:hi] = True
        factor = planet_factor(g, p.rs, p.ms, row["mp_used_me"] * M_EARTH, shift)
        fac = factor(lcd.time, lcd.cadence_s)
        if mode == "transit":
            fac, out["transit_match"] = transit_matched(factor, lcd.time, lcd.cadence_s, c["trans"], row, g, shift)
        elif mode.startswith("moon:"):
            from exomoons import inject
            _, R, F = mode.split(":")
            mf, info = inject.moon_factor(dict(g, T0=g["T0"] + shift), p.rs, p.ms, row["mp_used_me"] * M_EARTH,
                                          float(R), float(F), np.random.default_rng(seed))
            fac = fac * mf(lcd.time, lcd.cadence_s)
            out.update(r_moon_re=float(R), a_frac=float(F), moon_depth_ppm=info["moon_depth_ppm"],
                       per_moon_d=info["per_moon_d"], M_moon_me=info["M_moon_me"])
        lc2 = lcd.select(~real)
        lc2.flux *= fac[~real]
        if lc2.sap is not None:
            lc2.sap *= fac[~real]
        p2 = p.copy()
        p2["t0"] = p.t0 + shift
        st = c["st"]
        pl2 = st["pl"].copy()
        pl2.loc[pl2.pid == pid, "t0"] = p.t0 + shift
        flat0, sig0, ok_fake, fits = search.first_pass(lc2, pl2, st["durs"])
        g2_, why = fits[pid]
        if why != "ok":
            out.update(stage="planet fit", why=why)
            return out
        st2 = dict(st, lcd=lc2, pl=pl2, flat0=flat0, sig0=sig0, ok0=ok_fake, fits=fits)
        keep2, note = search.planet_keep(pid, st2)
        res, rows, o, extra = search.analyse_planet(p2, g2_, lc2, keep2, note, seed=seed)
        r2 = search_row(p2, int(row["tic"]), st2, g2_, why)
        if mode.startswith("moon:"):
            out.update(inject.recovery_diagnostics(info,res))
        if res.get("det_skipped"):
            raise RuntimeError(res["det_skipped"])
        r2.update(res)
        r2.update(ctx)
        r2 = signals(r2, json.loads((RESULTS / "calibration.json").read_text()))
        out.update(dlnz=r2.get("dlnz"), det_candidate=r2.get("det_candidate"),
                   **{k: bool(r2.get(k)) for k in ["sig_pandora", "sig_ttv", "sig_tdv", "sig_ose"]})
        cc = dict(row=r2, extra=extra or {}, st=st2, p=p2, g=g2_, why=why, keep=keep2, lcd=lc2,
                  trans=pd.DataFrame(rows) if rows else vet._transits("__none__"))
        if diagnostic is not None:
            return dict(out, diagnostic=diagnostic(cc))
        if np.isfinite(g2._num(r2.get("dlnz"))) and r2["dlnz"] >= 3 and (extra or {}).get("det_best"):
            r2.update(g2.consist_part(cc))
        sig_old, sig_new = bool(r2.get("sig_pandora")), g2.sig_pandora_v2(r2)
        other = any(bool(r2.get(k)) for k in ["sig_ttv", "sig_tdv", "sig_ose"])
        out.update(sig_pandora_v2=sig_new)
        if not (sig_old or sig_new or other):
            out.update(stage="detection", why="no signal", survives_old=False, survives_v2=False)
            return out
        v = vet.vet_base(pid, cc)
        gone = _parts_run(pid, cc, v, sig_old, sig_new)
        v["pandora_checks"] = "run" if (sig_old or sig_new) else "no Pandora signal"
        v["pandora_cancelled"] = ",".join(gone)
        m = {**r2, **{k: val for k, val in v.items() if k != "pid"}, **physical_bounds(r2, rows)}
        m["det_warnings_vet"] = v.get("det_warnings")
        m["sig_pandora_old"] = sig_old
        out["record"] = json.dumps(search._jsonable({k: val for k, val in m.items()
                                                     if not isinstance(val, (list, dict, np.ndarray))}), default=str)
        old_rej, _ = vet.screen_flags(m, gauntlet="v1", differential=DIFF_ONLY) if (sig_old or other) else (["no signal (old rules)"], [])
        new_rej, _ = g2.flags_v2(m, require_complete=not DIFF_ONLY, differential=DIFF_ONLY)
        out.update(stage="screening", flags_old=" ; ".join(old_rej), flags_v2=" ; ".join(new_rej),
                   survives_old=not old_rej, survives_v2=not new_rej)
    except Exception as e:  # noqa: BLE001
        import traceback
        out.update(stage="error", why=f"{type(e).__name__}: {e}", traceback=traceback.format_exc()[-1500:])
    finally:
        out["minutes"] = (time.time() - t0) / 60
    return out


def verify_control_resume(old, jobs, mode):
    expected = {(pid, int(seed)): shift for pid, shift, seed, _, _ in jobs}
    if len(expected) != len(jobs) or old.duplicated(["pid", "seed"]).any() or "mode" not in old or not old["mode"].eq(mode).all():
        raise ValueError("Duplicate placements or different control treatment")
    for row in old.itertuples():
        shift = expected.get((row.pid, int(row.seed)))
        if shift is None or not np.isclose(shift, row.shift_d, rtol=1e-14, atol=1e-14):
            raise ValueError("Changed control placement")


if __name__ == "__main__":
    from exomoons import search
    from exomoons.config import RESULTS
    from planet_only_fpr import placements
    outname, mode, n, workers, pids = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4]), sys.argv[5:]
    if mode not in ("constant", "transit") and not mode.startswith("moon:"):
        sys.exit("MODE: constant, transit or moon:R:F")
    from exomoons import gauntlet2 as g2
    bad = sorted(set(pids) - g2.confirmed_pids())
    if bad:
        sys.exit(f"not confirmed planets (the study is on confirmed planets only): {bad}")
    ranked = pd.read_csv(RESULTS / "search_results_ranked.csv", low_memory=False).set_index("pid")
    periods = {pid: json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())["row"]["g_P"]
               for pid in pids}
    jobs = []
    for pid, shift, seed in placements(periods, n, 7):  # the same phases for both modes (seed 7, as planet_only_fpr)
        ctx = {k: ranked.loc[pid, k] for k in ["ttv_flag", "ecc_cat"] if k in ranked.columns}
        jobs.append((pid, shift, seed, mode, {k: (None if pd.isna(v) else v) for k, v in ctx.items()}))
    outp = RESULTS / "v2" / outname
    from exomoons.provenance import digest, run_identity
    design = digest(run_identity("gauntlet_v2_controls.py", "gauntlet_v2_e2e.py", "planet_only_fpr.py",
                                 "kepler_end_to_end.py"), g2.rule_version(), jobs,
                    [(search.OUT / search.safe_name(p) / "summary.json").read_text() for p in pids])
    rows = []
    if outp.exists():
        old = pd.read_csv(outp)
        verify_control_resume(old, jobs, mode)
        if "design_hash" not in old or not old.design_hash.eq(design).all():
            raise ValueError("Control design changed or unverified. Choose a new output file.")
        rows = old[old.stage != "error"].to_dict("records")
    done = {(r["pid"], int(r["seed"])) for r in rows}
    jobs = [j for j in jobs if (j[0], j[2]) not in done]
    print(f"{len(jobs)} {mode} controls on {len(pids)} planets ({len(done)} done)", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, j) for j in jobs]
        for i, fut in enumerate(as_completed(futs), 1):
            rows.append(dict(fut.result(), design_hash=design))
            if i % 5 == 0 or i == len(futs):
                tmp = outp.with_suffix(".tmp")
                pd.DataFrame(rows).to_csv(tmp, index=False)
                tmp.replace(outp)
                print(f"{i}/{len(futs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    print("done", flush=True)
