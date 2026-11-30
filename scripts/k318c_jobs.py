"""Kepler-318 c (KOI-1779.02) deep-dive: false-alarm and injection jobs, one JSON per job in results_kepler/k318c/<kind>/.
Several runners can work on the same kind at once (each job is claimed with an exclusive file), and a stopped run
resumes where it left off.

Cadence modes (k318c_common.keep_for): orig (the search's), origfair (the search's rejection recomputed around the
fake transit), fix (multi-cadence 'outlier' runs kept), fixclean (fix + transits beside holes > 2 h dropped).

kinds:
  fpr   1000 planet-only placements (after Heller & Hippke 2024, as scripts/planet_only_fpr.py): the planet's own
        fitted transit, without a moon, at shifts stratified over 0.15-0.85 P (real transits left out).
        fixclean (all): the default test; the aligned and outside-the-transit tests when ln B >= ALIGN_MIN;
        every GP_EVERY-th: the screening's GP rerun (one SHO term);
        every SUB_EVERY-th: the default test in modes fix and origfair (the original test made fair).
  inj   the planet+moon solution that the default test fitted to the real transits (det_best), its moon radius
        scaled by R_SCALES, injected at 15 of the fpr shifts (fixclean): default, GP (GP2 too at full size). Paired
        with the fpr job at that shift (same noise, no moon): does the GP keep a moon like the claimed one?
  real  the real light curve in modes fix and fixclean (default, GP, GP2, rotation GP, massless-moon GPs, aligned,
        outside-the-transit), and in fixclean with the claimed moon's own dips multiplied onto the real transits.

Usage: k318c_jobs.py run KIND WORKERS | merge KIND"""
import json
import multiprocessing as mp
import os
import sys
import time
import warnings
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
# the pipeline as it was when these runs started (22:00, 29 Nov 2026): another session edits src/exomoons meanwhile,
# and the real transits and the fakes must be analysed by the same code (config.ROOT resolves to the project root)
FROZEN = os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), ".k318c_frozen")
if os.path.isdir(FROZEN):
    sys.path.insert(0, FROZEN)
os.environ.setdefault("EXOMOONS_RUN", "kepler")
warnings.filterwarnings("ignore")

N_FPR = 1000
ALIGN_MIN = 150.0
GP2 = os.environ.get("K318_GP2", "sho_q")
GP_EVERY = 10     # the screening's GP rerun (one SHO term) on every GP_EVERY-th placement (~330 CPU-s each)
SUB_EVERY = 8     # modes fix and origfair on every SUB_EVERY-th placement
R_SCALES = (0.5, 0.75, 1.0)
INJ_SHIFTS = list(range(0, N_FPR, 70))   # 15 shifts, all GP_EVERY placements (paired GP controls)


def out_dir(kind):
    from exomoons.config import RESULTS
    d = RESULTS / "k318c" / kind
    d.mkdir(parents=True, exist_ok=True)
    return d


def fpr_shift(i, P):
    """Stratified shifts over 0.15-0.85 P (even coverage, so that ln B can also be mapped against the shift)."""
    u = np.random.default_rng(318_000 + i).uniform()
    return float((0.15 + 0.7 * (i + u) / N_FPR) * P)


def job_list(kind):
    if kind == "fpr":
        return [f"{i:04d}" for i in range(N_FPR)]
    if kind == "inj":
        return [f"{i:04d}_r{r:.2f}" for i in INJ_SHIFTS for r in R_SCALES]
    if kind == "real":
        return ["fix_r0.00", "fixclean_r0.00"] + [f"fixclean_r{r:.2f}" for r in R_SCALES]
    raise ValueError(kind)


def _default(c2, out, seed, tag=""):
    from exomoons import search
    t0 = time.time()
    res, rows, o, extra = search.analyse_planet(c2["p"], c2["g"], c2["lcd"], c2["keep"], [], seed=seed)
    keys = ["status", "n_epochs", "n_good", "dlnz", "det_candidate", "jk_passed", "jk_top_share", "moon_r_moon_med",
            "moon_per_moon_med", "moon_M_moon_over_M_planet_med"]
    out.update({f"{k}{tag}": res.get(k) for k in keys})
    if extra is not None and "jackknife" in extra:
        jk = extra["jackknife"]
        out[f"jk_epochs{tag}"] = list(map(int, jk.get("epochs", [])))
        out[f"jk_dchi2_epochs{tag}"] = [float(x) for x in jk.get("dchi2_epochs", [])]
    out[f"t_default{tag}_s"] = time.time() - t0
    return res, rows


def _gp(c2, out, variant, key, seed, light=False):
    import k318c_common as K
    t0 = time.time()
    r = K.gp_detect_with(c2, variant, seed=seed, light=light)
    out.update({f"dlnz_{key}": r.get("dlnz"), f"cand_{key}": r.get("candidate"), f"error_{key}": r.get("error"),
                f"{key}_model": r.get("gp"), f"{key}_r_moon": r.get("moon_r_moon"),
                f"{key}_M_ratio": r.get("moon_M_moon_over_M_planet"), f"t_{key}_s": time.time() - t0})


def _aligned(c2, out, res, rows):
    from exomoons import vet
    if res.get("det_candidate") and rows is not None and (res.get("dlnz") or 0) >= ALIGN_MIN:
        t0 = time.time()
        cc = dict(c2, trans=pd.DataFrame(rows), row=res)
        out.update(vet._massless_moon(cc, aligned=True))
        out.update(vet._outside_transit(cc))
        out["t_aligned_s"] = time.time() - t0


def job(kind, jid):
    import k318c_common as K
    d = out_dir(kind)
    res_path, claim = d / f"{jid}.json", d / f"{jid}.claim"
    if res_path.exists():
        return None
    try:
        fd = os.open(claim, os.O_CREAT | os.O_EXCL | os.O_WRONLY)
        os.write(fd, str(os.getpid()).encode())
        os.close(fd)
    except FileExistsError:
        return None
    t0 = time.time()
    out = dict(kind=kind, jid=jid)
    try:
        c = K.context()
        g, lcd = c["g"], c["lcd"]
        if kind in ("fpr", "inj"):
            i = int(jid.split("_")[0])
            shift, seed = fpr_shift(i, g["P"]), 20_000 + i
            if kind == "fpr":
                from planet_only_fpr import planet_factor
                from exomoons.physics import M_EARTH
                fac = planet_factor(g, c["p"].rs, c["p"].ms, c["row"]["mp_used_me"] * M_EARTH, shift)(
                    lcd.time, lcd.cadence_s)
            else:
                rs = float(jid.split("_r")[1])
                best = K.best_fit()["moon"]
                _, fac = K.model_flux(best, lcd.time, lcd.cadence_s, shift=shift, r_moon_scale=rs)
                out.update(r_scale=rs, r_moon_inj=best["r_moon"] * rs, inj_min_ppm=1e6 * float(1 - fac.min()))
            p2, g2, lc2, notreal = K.shifted_copy(c, shift, fac)
            out.update(shift_d=shift, seed=seed)
            keep_fc, info = K.keep_for(c, "fixclean", T0=g2["T0"])
            out.update(n_kept_transits=info["n_kept"], n_dropped_transits=info["n_dropped"])
            c2 = dict(p=p2, g=g2, lcd=lc2, keep=keep_fc & notreal)
            res, rows = _default(c2, out, seed)
            if kind == "inj" or i % GP_EVERY == 0:
                _gp(c2, out, "sho", "gp", seed)
            if kind == "inj" and out.get("r_scale") == 1.0:
                _gp(c2, out, GP2, "gp2", seed)
            _aligned(c2, out, res, rows)
            if kind == "fpr" and i % SUB_EVERY == 0:
                for mode in ("fix", "origfair"):
                    k, _ = K.keep_for(c, mode, T0=g2["T0"], flux=lc2.flux, t0_shift=shift)
                    _default(dict(c2, keep=k & notreal), out, seed, tag=f"_{mode}")
        elif kind == "real":
            mode, rs = jid.split("_r")[0], float(jid.split("_r")[1])
            keep, info = K.keep_for(c, mode)
            out.update(mode=mode, r_scale=rs, **{k: v for k, v in info.items()})
            lc2 = lcd
            if rs > 0:
                best = K.best_fit()["moon"]
                fp, ft = K.model_flux(best, lcd.time, lcd.cadence_s, r_moon_scale=rs)
                lc2 = lcd.select(np.ones(len(lcd), bool))
                lc2.flux = lcd.flux * (ft / fp)   # the moon's own dips (and its overlap with the planet) only
                out["moon_only_min_ppm"] = 1e6 * float(1 - (ft / fp).min())
            c2 = dict(p=c["p"], g=g, lcd=lc2, keep=keep)
            res, rows = _default(c2, out, 1)
            _gp(c2, out, "sho", "gp", 1)
            _gp(c2, out, GP2, "gp2", 1)
            if rs == 0:
                _gp(c2, out, "rotation", "gp_rot", 1)
                _gp(c2, out, "sho", "gp_light", 1, light=True)
                _gp(c2, out, GP2, "gp2_light", 1, light=True)
                _aligned(c2, out, dict(res, dlnz=max(res.get("dlnz") or 0, ALIGN_MIN)), rows)
    except Exception as ex:  # noqa: BLE001
        import traceback
        out["error"] = f"{type(ex).__name__}: {ex}"
        out["traceback"] = traceback.format_exc()[-2000:]
    out["minutes"] = (time.time() - t0) / 60
    res_path.write_text(json.dumps(out, default=lambda x: x.item() if hasattr(x, "item") else str(x)))
    claim.unlink(missing_ok=True)
    return out


def merge(kind):
    from exomoons.config import RESULTS
    d = out_dir(kind)
    rows = [json.loads(p.read_text()) for p in sorted(d.glob("*.json"))]
    df = pd.DataFrame(rows)
    df.to_csv(RESULTS / "k318c" / f"{kind}.csv", index=False)
    return df


if __name__ == "__main__":
    cmd, kind = sys.argv[1], sys.argv[2]
    if cmd == "merge":
        print(len(merge(kind)), "rows")
        sys.exit()
    workers = int(sys.argv[3])
    d = out_dir(kind)
    todo = [j for j in job_list(kind) if not (d / f"{j}.json").exists() and not (d / f"{j}.claim").exists()]
    todo = [todo[k] for k in np.random.default_rng(0).permutation(len(todo))]  # partial results stay representative
    print(f"{kind}: {len(todo)} jobs to do with {workers} workers", flush=True)
    t0, n = time.time(), 0
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, kind, j) for j in todo]
        for fut in as_completed(futs):
            r = fut.result()
            if r is None:
                continue
            n += 1
            if n % 10 == 0 or n <= 3:
                print(f"{n} done  {(time.time() - t0) / 60:.1f} min  last: {r.get('jid')} dlnz {r.get('dlnz')} "
                      f"gp {r.get('dlnz_gp')} {r.get('error', '')}", flush=True)
    merge(kind)
