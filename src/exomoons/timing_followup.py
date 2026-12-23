"""Profile real events and compare chronological predictions for timing triggers."""

import json

import numpy as np
import pandas as pd
from astropy.io import fits

from . import transit as tr
from .config import BKJD0, BTJD0
from .timing_score import CAPS, disk_solution, limits, scan


def predict(epoch, ratio, data, train, model, bounds=None, cap=0.5, frequency=None):
    """Return timing and duration predictions, independently refitting each baseline."""
    t, d, et, ed = data
    n = len(epoch)
    sigma = np.r_[et, ed]
    y = np.r_[t, d] / sigma
    base = np.zeros((2 * n, 3))
    base[:n, 0], base[:n, 1], base[n:, 2] = 1, epoch, 1
    mask = np.tile(train, 2)
    if model == "linear":
        frequencies = [0.0]
    elif model == "moon":
        if frequency is None:
            _, frequency = scan(
                epoch[train], ratio, data[:, train, None], bounds, (cap,)
            )
        frequencies = [frequency]
    else:
        m = 4 * int(np.ptp(epoch[train]))
        frequencies = (np.arange(m) + 0.5) / (2 * m)
    best = np.inf
    for f in frequencies:
        angle = 2 * np.pi * f * epoch
        c, s = np.cos(angle), np.sin(angle)
        h = np.pi * f * ratio if model == "moon" else 0
        X = (
            base
            if not f
            else np.column_stack(
                [
                    base,
                    np.r_[c * np.cos(h), -2 * s * np.sin(h)],
                    np.r_[s * np.cos(h), 2 * c * np.sin(h)],
                ]
            )
        )
        W = X / sigma[:, None]
        coef = np.linalg.lstsq(W[mask], y[mask], rcond=None)[0]
        if model == "moon" and bounds is not None:
            # Remove nuisance parameters before solving for the constrained wobble.
            baseline = W[mask, :3]
            q = np.linalg.qr(baseline)[0]
            design = W[mask, 3:]
            design = design - q @ (q.T @ design)
            H = design.T @ design
            u, v = design.T @ y[mask]
            limit = cap * bounds[0] * (3 / f**2) ** (1 / 3)
            coef[3:] = disk_solution(H[0, 0], H[0, 1], H[1, 1], u, v, limit)
            coef[:3] = np.linalg.lstsq(
                baseline, y[mask] - W[mask, 3:] @ coef[3:], rcond=None
            )[0]
        loss = np.sum((y[mask] - W[mask] @ coef) ** 2)
        if loss < best:
            best = loss
            result = (X @ coef).reshape(2, n), f, np.linalg.norm(coef[3:]), loss
    return result


def followup(r, folder, manifest, data, dest):
    from .lc import SPOC_BITMASK
    from .timing_audit import window

    cal = json.loads((folder / "calibration.json").read_text())
    t = (
        pd.read_csv(folder / "search" / r.pid / "transits.csv")
        .query("good")
        .sort_values("epoch")
    )
    fits_df = pd.read_csv(dest / "fits.csv").query("kind=='real'").set_index("epoch")
    g = {k[2:]: v for k, v in r.items() if k.startswith("g_")}
    ep = t.epoch.to_numpy()
    dur = g["T14"] * 1440
    values = np.array(
        [
            (t.Tc - t.Tc_pred) * 1440,
            (t.s - 1) * dur,
            t.Tc_err * 1440 * np.sqrt(cal["c_ttv"]),
            t.s_err * dur * np.sqrt(cal["c_tdv"]),
        ]
    )
    ratio = g["T14"] / g["P"]
    half = min(r.fit_halfwidth_d, 0.5 * g["T14"] + max(0.2, g["T14"]))
    noise = r.sigma_ppm * 1e-6 * r.beta
    models = ["linear", "sine"]
    bounds = limits(r)
    train = np.arange(len(ep)) < max(5, int(0.65 * len(ep)))
    if train.all():
        raise ValueError("Need at least six events for prediction")
    metrics = {"pid": r.pid, "n": len(ep), "test": int(sum(~train))}
    pred = {}
    for model in models:
        pred["full_" + model], _, _, loss = predict(
            ep, ratio, values, np.ones(len(ep), bool), model
        )
        metrics[model + "_chi2"] = loss
        pred[model], _, _, _ = predict(ep, ratio, values, train, model)
        metrics[model + "_test"] = np.sum(
            ((values[:2, ~train] - pred[model][:, ~train]) / values[2:, ~train]) ** 2
        )
    # Select ranks independently on the early subset. The test score belongs to
    # a rank/cap strategy, not an orbit selected after seeing the later events.
    early = []
    scan(ep[train], ratio, values[:, train, None], bounds, CAPS, early)
    train_freq = {(p["cap"], p["rank"]): p["frequency"] for p in early}
    peaks = pd.read_csv(dest / "peaks.csv").query("kind=='archive'")
    solutions = []
    for peak in peaks.itertuples():
        f = peak.frequency
        full, _, amp, loss = predict(
            ep, ratio, values, np.ones(len(ep), bool), "moon", bounds, peak.cap, f
        )
        if not np.isclose(loss, peak.chi2, atol=1e-5):
            raise ValueError(f"{r.pid}: rerun scoring with the same archive")
        hill = (3 / f**2) ** (1 / 3)
        frac = amp / (bounds[0] * hill)
        key = (
            "moon"
            if peak.cap == CAPS[0] and peak.rank == 1
            else f"moon_{peak.cap}_{peak.rank}"
        )
        pred["full_" + key] = full
        early_f = train_freq.get((peak.cap, peak.rank))
        solution = {
            "model": key,
            "cap": peak.cap,
            "rank": peak.rank,
            "frequency": f,
            "period_hours": peak.period_hours,
            "hill": hill,
            "mass_fraction": frac,
            "at_cap": np.isclose(frac, peak.cap),
            "chi2": loss,
            "p_joint": peak.p_joint,
            "linear_gain": metrics["linear_chi2"] - loss,
            "sine_gain": metrics["sine_chi2"] - loss,
            "train_frequency": early_f,
        }
        if early_f is not None:
            pred[key], _, _, _ = predict(
                ep, ratio, values, train, "moon", bounds, peak.cap, early_f
            )
            models.append(key)
            loss_test = np.sum(
                ((values[:2, ~train] - pred[key][:, ~train]) / values[2:, ~train]) ** 2
            )
            solution.update(
                test_chi2=loss_test, test_vs_sine=metrics["sine_test"] - loss_test
            )
            if key == "moon":
                metrics.update(
                    moon_chi2=loss,
                    frequency=f,
                    hill=hill,
                    mass_fraction=frac,
                    moon_test=loss_test,
                )
        solutions.append(solution)
    grids, records = [], []
    dt = np.linspace(-min(0.6 * dur, 432), min(0.6 * dur, 432), 121)
    dd = np.linspace(-0.6 * dur, 1.5 * dur, 43)
    paths = manifest.set_index("filename").path
    for i, ev in enumerate(t.itertuples()):
        block = fits_df.loc[ev.epoch, "block"]
        with fits.open(data / paths.loc[block], memmap=False) as h:
            a = h[1].data
            time = a["TIME"].astype(float)
            flux = a["PDCSAP_FLUX"].astype(float)
            if "SAP_QUALITY" in a.names and "QUALITY" not in a.names:
                time += BKJD0 - BTJD0
                flag = a["SAP_QUALITY"]
            else:
                flag = a["QUALITY"]
            good = np.isfinite(time + flux) & (flag == 0)
            if sum(good & (abs(time - ev.Tc_pred) < half)) < tr.MIN_PTS_TRANSIT:
                good = np.isfinite(time + flux) & ((flag & SPOC_BITMASK) == 0)
            x, y = window(time[good], flux[good], ev.Tc_pred, half, noise, g["depth"])
        tmpl = tr.Template(g, [ev.cadence_s])

        def shape(offset, change, x=x, tmpl=tmpl, ev=ev):
            phase = (x - offset / 1440) / (1 + change / dur)
            return np.interp(phase, tmpl.dt, tmpl.shape[ev.cadence_s], left=0, right=0)

        weights = np.full(len(x), noise**-2)
        costs = np.array(
            [tr._chi2_linear(x, y - 1, weights, shape(dt[:, None], d))[0] for d in dd]
        )
        grids.append(costs - costs.min())
        record = {
            "epoch": ev.epoch,
            "test": not train[i],
            "fixed_dt": dt[costs[12].argmin()],
        }
        for model in pred:
            offset, change = pred[model][:, i]
            record[model] = (
                tr._chi2_linear(x, y - 1, weights, shape(offset, change)[None])[0][0]
                if change > -0.99 * dur
                else np.nan
            )
        records.append(record)
    np.savez_compressed(
        dest / "profiles.npz",
        epoch=ep,
        dt=dt,
        dur=dd,
        delta_chi2=np.array(grids, dtype="f4"),
    )
    events = pd.DataFrame(records)
    events.to_csv(dest / "predictions.csv", index=False)
    for model in models[1:]:
        diff = (events.linear - events[model])[~train]
        if model in ("moon", "sine"):
            metrics[model + "_flux_gain"] = diff.sum(skipna=False)
    for solution in solutions:
        key = solution["model"]
        for baseline in ("linear", "sine"):
            solution["full_flux_vs_" + baseline] = (
                events["full_" + baseline] - events["full_" + key]
            ).sum(skipna=False)
        if key in events:
            solution["flux_vs_linear"] = (events.linear - events[key])[~train].sum(
                skipna=False
            )
            solution["flux_vs_sine"] = (events.sine - events[key])[~train].sum(
                skipna=False
            )
    pd.DataFrame(solutions).to_csv(dest / "solutions.csv", index=False)
    pd.DataFrame([metrics]).to_csv(dest / "followup.csv", index=False)
    print(metrics, flush=True)
