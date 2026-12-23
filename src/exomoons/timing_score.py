"""Empirical calibration of paired transit timing and duration statistics."""

import json

import numpy as np
import pandas as pd
from numba import njit
from scipy.signal import find_peaks

ALPHA = 0.05
CAPS = (0.50, 0.25, 0.10, 0.05)


def trigger(timing, joint):
    return timing < ALPHA and joint < ALPHA


def limits(r):
    """Hill crossing time in minutes and the inner limit in Hill radii."""
    crossing = r.g_P * 1440 / (2 * np.pi) * (r.mp_used_me / (332946 * r.ms)) ** (1 / 3)
    inner = r.tau_roche_d / r.t_hill_d
    if not (0 < inner < 0.4895 and np.isfinite(crossing)):
        raise ValueError(f"{r.pid}: no usable circular moon interval")
    return crossing, inner


@njit
def disk_solution(a, b, d, u, v, limit):
    """Solve the profiled 2D least squares on a disk, including its boundary."""
    det = a * d - b * b
    x, y = (d * u - b * v) / det, (a * v - b * u) / det
    if x * x + y * y <= limit * limit:
        return x, y
    # The norm of (H + lambda I)^-1 g decreases with lambda.
    lo, hi = 0.0, np.sqrt(u * u + v * v) / limit
    for _ in range(45):
        mid = (lo + hi) * 0.5
        denom = det + mid * (a + d + mid)
        x, y = ((d + mid) * u - b * v) / denom, ((a + mid) * v - b * u) / denom
        if x * x + y * y > limit * limit:
            lo = mid
        else:
            hi = mid
    denom = det + hi * (a + d + hi)
    return ((d + hi) * u - b * v) / denom, ((a + hi) * v - b * u) / denom


@njit
def update_maxima(A, B, D, U, V, scale, caps, best, save):
    # The unrestricted gain bounds every constrained fit from above.
    profile = np.zeros((len(caps), len(A)))
    for i in range(len(A)):
        for j in range(A.shape[1]):
            a, b, d, u, v = A[i, j], B[i, j], D[i, j], U[i, j], V[i, j]
            det = a * d - b * b
            if a <= 0 or d <= 0 or det <= 1e-10 * a * d:
                continue
            upper = (d * u * u - 2 * b * u * v + a * v * v) / det
            if not (save and j == 0) and upper <= best[-1, j]:
                continue
            for k, cap in enumerate(caps):
                if not (save and j == 0) and upper <= best[k, j]:
                    continue
                radius = cap * scale[i]
                if not (save and j == 0):
                    # Any nonnegative multiplier yields a dual upper bound.
                    # Prune controls only when even that bound loses.
                    norm2 = u * u + v * v
                    lam = np.sqrt(norm2) / radius - (a + d) * 0.5
                    if lam > 0:
                        bound = (upper * det + lam * norm2) / (
                            det + lam * (a + d + lam)
                        ) + lam * radius * radius
                        if bound < best[k, j] - 1e-10:
                            continue
                x, y = disk_solution(a, b, d, u, v, radius)
                gain = 2 * (x * u + y * v) - a * x * x - 2 * b * x * y - d * y * y
                best[k, j] = max(best[k, j], gain)
                if save and j == 0:
                    profile[k, i] = gain
    return profile


def matched_indices(blocks, pool, draws, rng):
    """Permute independent control windows within each file without reuse in a series."""
    indices = np.empty((draws, len(blocks)), int)
    for name in np.unique(blocks):
        loc = np.flatnonzero(blocks == name)
        choices = np.flatnonzero(pool == name)
        if len(choices) < len(loc):
            raise ValueError(f"Insufficient controls in {name}")
        order = rng.random((draws, len(choices))).argsort(axis=1)
        indices[:, loc] = choices[order[:, : len(loc)]]
    return indices


def residuals(y, w, epoch):
    """Project out the linear timing ephemeris or mean duration for each series."""

    def avg(a):
        return (a * w).sum(axis=0) / w.sum(axis=0)

    z = y - avg(y)
    basis = [w / np.sqrt(w.sum(axis=0))]
    if epoch is not None:
        x = epoch[:, None] - avg(epoch[:, None])
        xx = (x * x * w).sum(axis=0)
        z -= x * ((x * w * z).sum(axis=0) / xx)
        basis.append(x * w / np.sqrt(xx))
    return z, basis


def moments(c, s, w, z, basis):
    """Weighted sine and cosine normal equations after projecting out baseline."""
    a, b, d = (c * c) @ w, (c * s) @ w, (s * s) @ w
    for v in basis:
        u, t = c @ v, s @ v
        a -= u * u
        b -= u * t
        d -= t * t
    return a, b, d, c @ (w * z), s @ (w * z)


def scan(epoch, ratio, data, bounds=None, caps=(1.0,), profiles=None):
    """Maximize joint gain on a uniform alias grid. Column zero contains observations."""
    t, d, et, ed = data
    wt, wd = et**-2, ed**-2
    z, q = residuals(t, wt, epoch)
    y, r = residuals(d, wd, None)
    stat = np.stack([(z * z * wt).sum(axis=0), (y * y * wd).sum(axis=0)])
    # Integer cycles have identical sampled phases but distinct contact offsets.
    # Mid-bin frequencies avoid singular integer and half-integer designs.
    m = 4 * int(np.ptp(epoch))
    alias = (np.arange(m) + 0.5) / (2 * m)
    angle = 2 * np.pi * alias[:, None] * epoch
    c, s = np.cos(angle), np.sin(angle)
    crossing, inner = (np.inf, 0.0) if bounds is None else bounds
    caps = np.asarray(caps, float)
    if np.any(caps <= 0) or np.any(np.diff(caps) > 0):
        raise ValueError("Mass caps must be positive in descending order")
    gain = np.zeros((len(caps), t.shape[1]))
    curves = []
    for start in range(0, t.shape[1], 128):
        sl = slice(start, start + 128)
        a, b, h, u, v = moments(c, s, wt[:, sl], z[:, sl], [i[:, sl] for i in q])
        l, j, k, x, y1 = moments(c, s, wd[:, sl], y[:, sl], [i[:, sl] for i in r])
        for integer in range(5, 26):
            for sign in (-1, 1):
                f = integer + sign * alias
                hill = (3 / f**2) ** (1 / 3)
                valid = (hill <= 0.4895) & (hill >= inner) & (f <= 25)
                if not valid.any():
                    continue
                phi = np.pi * f[:, None] * ratio
                p = np.cos(phi)
                o = 2 * sign * np.sin(phi)
                A, B, D = (
                    p * p * a + o * o * k,
                    p * p * b - o * o * j,
                    p * p * h + o * o * l,
                )
                U, V = p * u - o * y1, p * v + o * x
                curve = update_maxima(
                    A[valid],
                    B[valid],
                    D[valid],
                    U[valid],
                    V[valid],
                    hill[valid] * crossing,
                    caps,
                    gain[:, sl],
                    start == 0,
                )
                if start == 0:
                    curves.append(np.vstack([f[valid], curve]))
    if not curves:
        raise ValueError("No sampled frequency inside orbital limits")
    table = np.hstack(curves)
    table = table[:, np.argsort(table[0])]
    if profiles is not None:
        for i, cap in enumerate(caps):
            power = table[i + 1]
            peaks = find_peaks(np.r_[-np.inf, power, -np.inf])[0] - 1
            for rank, k in enumerate(peaks[np.argsort(-power[peaks])[:5]], 1):
                profiles.append(
                    {
                        "cap": cap,
                        "rank": rank,
                        "frequency": table[0, k],
                        "joint": power[k],
                        "p_joint": (1 + np.sum(gain[i, 1:] >= power[k]))
                        / gain.shape[1],
                    }
                )
    return np.vstack([stat, gain]), table[0, table[1].argmax()]


def score(r, folder, dest, draws, seed, archive_draws=None):
    cal = json.loads((folder / "calibration.json").read_text())
    fits = pd.read_csv(dest / "fits.csv", keep_default_na=False, na_values=[""])
    archive = (
        pd.read_csv(folder / "search" / r.pid / "transits.csv").query("good").copy()
    )
    archive["dt"] = (archive.Tc - archive.Tc_pred) * 1440
    archive["dur"] = (archive.s - 1) * r.g_T14 * 1440
    archive["kind"] = "archive"
    archive["block"] = archive.epoch.map(
        fits.query("kind=='real'").set_index("epoch").block
    )
    assert archive.block.notna().all()
    df = pd.concat([archive, fits], ignore_index=True).query("good").copy()
    df["et"] = df.Tc_err * 1440 * np.sqrt(cal["c_ttv"])
    df["ed"] = df.s_err * r.g_T14 * 1440 * np.sqrt(cal["c_tdv"])
    ctrl = df.query("kind=='null'")
    columns = ["dt", "dur", "et", "ed"]
    pool = ctrl[columns].to_numpy()
    truth = json.loads((dest / "moons.json").read_text())
    results = []
    solutions = []
    bounds = limits(r)
    default_draws = draws
    for kind in ["archive", "real", "held"] + [f"moon{i}" for i in range(len(truth))]:
        draws = (
            archive_draws
            if kind == "archive" and archive_draws is not None
            else default_draws
        )
        if draws < 1:
            raise ValueError("A positive number of control draws is required")
        sample = df[df.kind == kind].sort_values("epoch")
        counts = ctrl.block.value_counts()
        needed = sample.block.value_counts()
        obs = sample[sample.block.map(counts).fillna(0) >= sample.block.map(needed)]
        summary = {
            "pid": r.pid,
            "name": r.pl_name,
            "kind": kind,
            "total": len(archive),
            "accepted": len(sample),
            "matched": len(obs),
            "controls": len(ctrl),
            "attempted": (fits.kind == "null").sum(),
            "t_outliers": (abs(ctrl.dt) > 3 * ctrl.et).mean(),
            "d_outliers": (abs(ctrl.dur) > 3 * ctrl.ed).mean(),
        }
        if kind.startswith("moon"):
            info = truth[int(kind[4:])]
            summary.update(
                radius=info["r_moon_re"], true_frequency=r.g_P / info["per_moon_d"]
            )
        if len(obs) >= 5:
            rng = np.random.default_rng(seed + int(r.tic))
            idx = matched_indices(obs.block.values, ctrl.block.values, draws, rng)
            data = np.concatenate([obs[columns].to_numpy()[None], pool[idx]]).T
            peaks = []
            stats, freq = scan(
                obs.epoch.to_numpy(), r.g_T14 / r.g_P, data, bounds, CAPS, peaks
            )
            for peak in peaks:
                peak.update(
                    kind=kind,
                    period_hours=24 * r.g_P / peak["frequency"],
                    chi2=stats[:2, 0].sum() - peak["joint"],
                )
                solutions.append(peak)
            summary.update(alpha=ALPHA, mass_cap=CAPS[0], draws=draws)
            summary["frequency"] = freq
            for key, values in zip(["timing", "duration", "joint"], stats):
                summary[key] = values[0]
                summary["p_" + key] = (1 + np.sum(values[1:] >= values[0])) / (
                    1 + draws
                )
            summary["trigger"] = trigger(summary["p_timing"], summary["p_joint"])
        results.append(summary)
    pd.DataFrame(solutions).to_csv(dest / "peaks.csv", index=False)
    report = pd.DataFrame(results)
    report.to_csv(dest / "scores.csv", index=False)
    print(
        r.pid,
        report.reindex(
            columns=["kind", "matched", "p_timing", "p_duration", "p_joint"]
        ).to_string(index=False),
        flush=True,
    )


def summarize(targets, output, mission):
    """Write sidecar results without modifying the frozen discovery catalog."""
    scores = pd.concat(
        [pd.read_csv(output / pid / "scores.csv") for pid in targets.pid]
    )
    follow = pd.concat(
        [pd.read_csv(output / pid / "followup.csv") for pid in targets.pid]
    )
    summary = scores.query("kind=='archive'").merge(
        follow.drop(columns="frequency"), on="pid", validate="one_to_one"
    )
    replay = scores.query("kind=='real'").set_index("pid")
    summary["replay_trigger"] = summary.pid.map(replay.trigger)
    summary["track"] = "dynamical"
    summary["name"] = summary.name.fillna(summary.pid)
    summary["status"] = "below empirical screen"
    summary.loc[summary.trigger.isna(), "status"] = "insufficient controls"
    summary.loc[summary.trigger.eq(True), "status"] = "timing trigger only"
    # Never promote automatically. A significant timing signal can have other causes.
    summary.to_csv(output / f"{mission}_timing.csv", index=False)
    scores[~scores.kind.isin(["archive", "real"])].to_csv(
        output / f"{mission}_injections.csv", index=False
    )
    print(
        summary[["name", "p_timing", "p_duration", "p_joint", "status"]].to_string(
            index=False
        )
    )
