"""Per-target false-alarm rate (after Heller & Hippke 2024 and Kipping et al. 2022): inject the planet's own
best-fit transit, without a moon, at other orbital phases of the real light curve (the real transits masked), rerun
Pandora's planet+moon vs planet-only test, and count how often noise alone gives a moon (ln B > 3 with the jackknife
passed), and how often that 'moon' also survives the aligned test and shows evidence outside the transit. Each fake
gets its own first-pass cadence rejection, recomputed with the mask at the fake transit.
FPR_DEPTH_MATCH=1 gives each fake the real transit's depth in every (sector, product, cadence) group.
FPR_TRANSIT_MATCH=1 (added 2026-12-02, Kepler rerun review) gives each fake transit the timing offset, duration
stretch and depth of the real transit of the same epoch (see transit_matched); it replaces FPR_DEPTH_MATCH.
FPR_DEPTH_TEST=1 runs the free-depth test on each false moon. Use "both" for that test plus alignment and wings.
FPR_PLACEMENTS points to a previous trial CSV to replay its exact shifts. Without it, each planet has a
reproducible random stream independent of the target list. FPR_ONLY=pid:seed,... runs a subset.
Usage: planet_only_fpr.py OUT.csv N_PER_TARGET WORKERS PID [PID ...]"""
import json
import multiprocessing as mp
import os
import sys
import time
import warnings
import zlib
from concurrent.futures import ProcessPoolExecutor, as_completed

import numpy as np
import pandas as pd

warnings.filterwarnings("ignore")


def planet_factor(g, rs, ms, mp_kg, shift):
    """Planet-only transit (Pandora with a zero-radius, massless moon) at the ephemeris shifted by `shift` days."""
    import pandoramoon as pandora
    from exomoons.physics import R_SUN
    common = (g["u1"], g["u2"], rs * R_SUN, g["P"], g["aR"], g["k"], g["b"], 0.0, 0.0, g["T0"] + shift, 0.0, mp_kg)

    def factor(t, cad):
        t = np.ascontiguousarray(t, dtype=float)
        cad = np.asarray(cad, float)
        from exomoons.transit import exposure_factor
        k = exposure_factor(cad)
        off = (np.arange(k) + 0.5 - k / 2) / k
        ts = np.ascontiguousarray((t[:, None] + off[None, :] * (cad[:, None] / 86400)).ravel())
        _, _, f0 = pandora.pandora_flux(*common, 0.0, 1.0, 0.0, 0.0, 90.0, 0.0, 0.0, 0.0, g["P"], k, 0.0, 1.0, ts)
        return np.asarray(f0)
    return factor


DEPTH_MATCH = os.environ.get("FPR_DEPTH_MATCH", "0") == "1"
TRANSIT_MATCH = os.environ.get("FPR_TRANSIT_MATCH", "0") == "1"
DEPTH_TEST = os.environ.get("FPR_DEPTH_TEST", "0")


def placements(periods, n, base_seed, replay=None):
    """One (target, shift in days, sampler seed) per placement, shared across control types."""
    if replay is not None:
        shifts = pd.read_csv(replay).set_index(["pid", "seed"], verify_integrity=True).shift_d
    jobs = []
    for pid, period in periods.items():
        rng = np.random.default_rng([base_seed, zlib.crc32(pid.encode())])
        for i in range(n):
            seed = base_seed * 1000 + i
            shift = float(shifts.loc[pid, seed]) if replay is not None else float(rng.uniform(0.15, 0.85) * period)
            if not 0 < shift < period:
                raise ValueError(f"Invalid phase shift for {pid} seed {seed}: {shift}")
            jobs.append((pid, shift, seed))
    return jobs


def depth_matched(fac, lcd, st, g):
    """Scale the fake's depth in each (sector, product, cadence) group by the real transit's depth there over the
    weighted mean of all groups (groups whose depth is not measured above 3 sigma keep the mean depth)."""
    from exomoons import dilution
    lab = dilution.group_labels(lcd, per_sector=True)
    dep = dilution.group_depths(lcd, st["flat0"], st["sig0"], st["ok0"], g, lab)
    use = {k: v for k, v in dep.items() if v[0] > 3 * v[1]}
    if not use:
        return fac, ""
    m, e = np.array([v[:2] for v in use.values()]).T
    mean = np.sum(m * e ** -2) / np.sum(e ** -2)
    r = {k: v[0] / mean for k, v in use.items()}
    scale = np.array([r.get(k, 1.0) for k in lab])
    return 1 + (fac - 1) * scale, "; ".join(f"{k}:{x:.3f}" for k, x in sorted(r.items()))


def transit_matched(factor, t, cad, trans, row, g, shift):
    """The fake with every transit copying the real transit of the same epoch: its O-C and duration stretch where
    the per-transit fit is good (the transits the aligned test moves; elsewhere on schedule at the template
    duration), and its depth wherever the per-transit fit measured one. Depths are shrunk toward their weighted
    mean by their errors (DerSimonian-Laird between-transit variance), so the fake gets the real transit-to-transit
    depth changes and not the measurement noise on top of the noise its own placement already has."""
    T0, P = float(row.get("T0_lin", np.nan)), float(row.get("P_lin", np.nan))
    if not (np.isfinite(T0) and np.isfinite(P)):
        T0, P = g["T0"], g["P"]
    tr_ = trans[np.isfinite(trans.Tc_pred)] if len(trans) else trans
    good = tr_[tr_.good.astype(bool) & np.isfinite(tr_.Tc) & np.isfinite(tr_.s) & (tr_.s > 0)]
    oc = dict(zip(good.epoch.astype(int), good.Tc - (T0 + good.epoch * P)))
    st = dict(zip(good.epoch.astype(int), good.s))
    dd = tr_[np.isfinite(tr_.delta) & np.isfinite(tr_.delta_err) & (tr_.delta_err > 0)]
    ratio = {}
    if len(dd) >= 2:
        d, e = dd.delta.to_numpy(float), dd.delta_err.to_numpy(float)
        w = e ** -2
        mu = np.sum(w * d) / np.sum(w)
        q = np.sum(w * (d - mu) ** 2)
        tau2 = max(0.0, (q - (len(d) - 1)) / (np.sum(w) - np.sum(w ** 2) / np.sum(w)))
        if mu > 0:
            ratio = dict(zip(dd.epoch.astype(int), (mu + tau2 / (tau2 + e ** 2) * (d - mu)) / mu))
    ep = np.round((t - shift - T0) / P).astype(int)
    dt = np.array([oc.get(n, 0.0) for n in ep])
    s = np.array([st.get(n, 1.0) for n in ep])
    r = np.array([ratio.get(n, 1.0) for n in ep])
    centre = g["T0"] + shift + np.round((t - g["T0"] - shift) / g["P"]) * g["P"]
    f = factor(centre + (t - centre - dt) / s, np.asarray(cad, float) / s)
    note = (f"{len(oc)} transits shifted and stretched; {len(ratio)} depths, ratio "
            f"{min(ratio.values()):.3f}-{max(ratio.values()):.3f}" if ratio else f"{len(oc)} transits shifted; no depths")
    return 1 + (f - 1) * r, note


def job(args):
    import warnings
    warnings.filterwarnings("ignore")
    from exomoons import search, vet
    from exomoons import transit as tr
    from exomoons.physics import M_EARTH
    pid, shift, seed = args
    t0 = time.time()
    out = dict(pid=pid, shift_d=shift, seed=seed, depth_matched=DEPTH_MATCH, depth_test_mode=DEPTH_TEST)
    out["transit_matched"] = TRANSIT_MATCH
    try:
        c = vet._context(pid)
        p, g, lcd, row = c["p"], c["g"], c["lcd"], c["row"]
        half = float(row.get("fit_halfwidth_d") or 2 * g["T14"]) + g["T14"]
        real = np.abs(tr.phase(lcd.time, g["T0"], g["P"])) < half
        for tc in c["trans"].loc[c["trans"].good, "Tc"]:
            lo, hi = np.searchsorted(lcd.time, (tc - half, tc + half))
            real[lo:hi] = True
        factor = planet_factor(g, p.rs, p.ms, row["mp_used_me"] * M_EARTH, shift)
        fac = factor(lcd.time, lcd.cadence_s)
        if TRANSIT_MATCH:
            fac, out["transit_match"] = transit_matched(factor, lcd.time, lcd.cadence_s, c["trans"], row, g, shift)
        elif DEPTH_MATCH:
            # give the fake the real transit's depth in every (sector, product, cadence) group, as measured on the
            # analysed light curve: neighbours' light and each product's contamination estimate change the depth
            # only where there is a transit, so a fake injected at one depth cannot inherit them
            fac, out["depth_match"] = depth_matched(fac, lcd, c["st"], g)
        lc2 = lcd.select(~real)
        lc2.flux *= fac[~real]
        if lc2.sap is not None:
            lc2.sap *= fac[~real]
        p2 = p.copy()
        p2["t0"] = p.t0 + shift
        # the fake gets its own first pass (mask moved to the fake transit, on the injected flux), as the search
        # would have made it had the transit been there: reusing the real transits' cadence rejection spared the
        # fakes the holes it cut beside the real transits (Kepler-318 c deep-dive, results_kepler/k318c)
        st = c["st"]
        pl2 = st["pl"].copy()
        pl2.loc[pl2.pid == pid, "t0"] = p.t0 + shift
        _, _, ok_fake, fits = search.first_pass(lc2, pl2, st["durs"])
        g2, why = fits[pid]
        if why != "ok":
            out.update(status=why, minutes=(time.time() - t0) / 60)
            return out
        out["g_P"] = g2["P"]
        keep2, _ = search.planet_keep(pid, dict(st, lcd=lc2, pl=pl2, ok0=ok_fake, fits=fits))
        out["n_rejected_fake"] = int((~ok_fake).sum())
        res, rows, o, extra = search.analyse_planet(p2, g2, lc2, keep2, [], seed=seed)
        out.update({k: res.get(k) for k in ["status", "det_skipped", "moon_tests_skipped", "n_epochs", "n_good", "dlnz", "det_candidate", "jk_passed",
                                            "moon_per_moon_med", "moon_r_moon_med",
                                            "moon_M_moon_over_M_planet_med"]})
        if res.get("det_candidate") and rows is not None:
            cc = dict(p=p2, g=g2, lcd=lc2, keep=keep2, trans=pd.DataFrame(rows), row=res, extra=extra)
            if DEPTH_TEST in ("1", "both"):
                out.update(vet.vet_pandora_part(pid, "depth", cc))
            if DEPTH_TEST != "1":
                out.update(vet.vet_pandora_part(pid, "aligned", cc))
                out.update(vet.vet_pandora_part(pid, "wing", cc))
    except Exception as e:  # noqa: BLE001
        out["error"] = f"{type(e).__name__}: {e}"
    out["minutes"] = (time.time() - t0) / 60
    return out


if __name__ == "__main__":
    from exomoons import search
    from exomoons.config import RESULTS
    outname, n, workers, pids = sys.argv[1], int(sys.argv[2]), int(sys.argv[3]), sys.argv[4:]
    periods = {pid: json.loads((search.OUT / search.safe_name(pid) / "summary.json").read_text())["row"]["g_P"]
               for pid in pids}
    jobs = placements(periods, n, int(os.environ.get("FPR_SEED", "7")), os.environ.get("FPR_PLACEMENTS"))
    only = os.environ.get("FPR_ONLY")
    if only:
        want = {tuple(x.rsplit(":", 1)) for x in only.split(",")}
        jobs = [j for j in jobs if (j[0], str(j[2])) in want]
        if len(jobs) != len(want):
            raise ValueError("Some requested planet-only placements are absent")
    from exomoons.provenance import run_identity, digest
    base = run_identity("planet_only_fpr.py")
    hashes = {p: digest(base, (search.OUT / search.safe_name(p) / "summary.json").read_text()) for p in pids}
    outp = RESULTS / outname
    rows = []
    if os.environ.get("FPR_RESUME") == "1" and outp.exists():
        previous = pd.read_csv(outp, dtype={"depth_test_mode": str}).set_index(["pid", "seed"], verify_integrity=True)
        remaining = []
        for pid, shift, seed in jobs:
            if (pid, seed) not in previous.index:
                remaining.append((pid, shift, seed))
                continue
            trial = previous.loc[pid, seed]
            if (not np.isclose(trial.shift_d, shift, atol=1e-10, rtol=0)
                    or trial.get("input_hash") != hashes[pid]
                    or trial.get("transit_matched") != TRANSIT_MATCH
                    or trial.depth_matched != DEPTH_MATCH or trial.depth_test_mode != DEPTH_TEST):
                raise ValueError(f"Existing control differs from the requested design for {pid}, seed {seed}")
            errors = trial.filter(regex=r"^error($|_)").dropna()
            if len(errors) or pd.notna(trial.get("det_skipped")) or str(trial.status).startswith("error"):
                remaining.append((pid, shift, seed))
            else:
                rows.append(dict(pid=pid, seed=seed, **trial.to_dict()))
        if len(previous) != len(rows) + sum((p, s) in previous.index for p, _, s in remaining):
            raise ValueError("Output contains trials outside the requested design")
        jobs = remaining
    print(f"{len(jobs)} planet-only injections on {len(pids)} planets", flush=True)
    t0 = time.time()
    with ProcessPoolExecutor(workers, mp_context=mp.get_context("spawn")) as ex:
        futs = [ex.submit(job, j) for j in jobs]
        for i, fut in enumerate(as_completed(futs), 1):
            result = fut.result()
            rows.append(dict(result, input_hash=hashes[result["pid"]]))
            if i % 10 == 0 or i == len(jobs):
                tmp = outp.with_suffix(".tmp")
                pd.DataFrame(rows).to_csv(tmp, index=False)
                tmp.replace(outp)
                print(f"{i}/{len(jobs)}  {(time.time() - t0) / 60:.1f} min", flush=True)
    d = pd.DataFrame(rows)
    if d.empty:
        sys.exit("No placements to run")
    for pid, s in d.groupby("pid"):
        assessed = s[s.get("dlnz", pd.Series(index=s.index, dtype=float)).notna()]
        cand = assessed.get("det_candidate", pd.Series(index=assessed.index, dtype=bool)).eq(True)
        al = s.get("cand_aligned", pd.Series(False, index=s.index)).fillna(False).astype(bool)
        wi = s.get("cand_wing", pd.Series(False, index=s.index)).fillna(False).astype(bool)
        print(f"{pid}: {len(s)} placements, {len(assessed)} tested; first-look triggers among tested {int(cand.sum())} ({cand.mean():.1%}); "
              f"of those passing the aligned test {int((cand & al).sum())}, outside the transit {int((cand & wi).sum())}",
              flush=True)
