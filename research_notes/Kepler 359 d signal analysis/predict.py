"""Two-fold held-out photodynamic prediction for KOI-2092.03 on archived Kepler windows.

From the repository root, run .venv/bin/python 'research_notes/Kepler 359 d signal analysis/predict.py'.
"""
import os

for key in ("NUMBA_NUM_THREADS", "OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS",
            "VECLIB_MAXIMUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[key] = "1"
os.environ["EXOMOONS_RUN"] = "kepler2_rerun"

import concurrent.futures
import json
from pathlib import Path

import numpy as np
import pandoramoon as pandora
from exomoons import depthfit, gauntlet2, search, vet

PID = "KOI-2092.03"
HERE = Path(__file__).parent


def one(fold):
    context = vet._context(PID)
    g, lcd, keep = (context[k] for k in ("g", "lcd", "keep"))
    _, lc, priors, _, _ = gauntlet2.window_likelihood(context, wide=False)
    cad, sector = lcd.cadence_s[keep], lcd.sector[keep]
    window_quarter = sector[lc["in_window"]]
    epoch = np.rint((lc["time"] - g["T0"]) / g["P"]).astype(int)
    in_transit = np.abs(lc["time"] - (g["T0"] + epoch * g["P"])) < g["T14"] / 2
    observed = np.unique(epoch[in_transit])
    quarter = {
        int(e): int(np.bincount(window_quarter[in_transit & (epoch == e)]).argmax())
        for e in observed
    }
    # Assign all data from an epoch together. Alternate the chronologically
    # ordered near-transit quarters so each fold has a long temporal baseline.
    ordered_quarters = sorted(set(quarter.values()))
    q_train = ordered_quarters[fold::2]
    train_epoch = sorted(e for e, q in quarter.items() if q in q_train)
    test_epoch = sorted(e for e, q in quarter.items() if q not in q_train)
    train, test = np.isin(epoch, train_epoch), np.isin(epoch, test_epoch)
    assert np.count_nonzero(train & test) == 0
    assert len(train_epoch) + len(test_epoch) == 16

    tau = depthfit.group_taus(lcd, keep)
    tl = search.planet_likelihood(lc, cad, sector, g["P"], sel=train, depth_tau=tau)
    vl = search.planet_likelihood(lc, cad, sector, g["P"], sel=test, depth_tau=tau)
    det = pandora.detect(tl, priors, recall=0.95, threads=1, seed=421 + fold)
    best = det["best"]
    moon, planet = [depthfit._model_flux0(vl, best[k]) for k in ("moon", "planet")]
    # Freeze all fitted dynamical parameters from training. Integrate the test
    # quarter depth nuisances under the same stored calibration in both models.
    delta_marginal = depthfit.loglike(vl, best["moon"]) - depthfit.loglike(vl, best["planet"])
    delta_chi2 = vl.inv_var * ((vl.data - planet)**2 - (vl.data - moon)**2)
    return dict(
        train_epochs=train_epoch, test_epochs=test_epoch,
        train_quarters=sorted(set(window_quarter[train].tolist())),
        test_quarters=sorted(set(window_quarter[test].tolist())),
        shared_quarters=sorted(set(window_quarter[train]) & set(window_quarter[test])),
        train_log_bayes_factor=det["dlnz"], train_candidate=det["candidate"],
        test_log_likelihood_gain_depth_integrated=float(delta_marginal),
        test_delta_chi_squared_fixed_depth=float(delta_chi2.sum()),
        fixed_depth_gain_by_test_epoch={
            str(e): float(delta_chi2[epoch[test] == e].sum()) for e in test_epoch
        },
        trained_moon_period_d=best["moon"]["per_moon"],
        trained_moon_radius_ratio=best["moon"]["r_moon"],
        trained_moon_radius_earth=best["moon"]["r_moon"] * best["moon"]["R_star"] / 6371000.,
        trained_moon_mass_earth=best["moon"]["M_moon"] / 5.9722e24,
        training_jackknife=det["jackknife"],
    )


if __name__ == "__main__":
    with concurrent.futures.ProcessPoolExecutor(2) as pool:
        futures = {pool.submit(one, fold): fold for fold in (0, 1)}
        output = {}
        for future in concurrent.futures.as_completed(futures):
            fold = futures[future]
            output[str(fold)] = future.result()
            target = HERE / "prediction.json"
            temporary = target.with_suffix(".tmp")
            temporary.write_text(json.dumps(output, indent=2) + "\n")
            temporary.replace(target)
            print(json.dumps({fold: output[str(fold)]}), flush=True)
