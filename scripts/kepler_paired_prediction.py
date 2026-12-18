"""Fit alternate observed epochs and score both orbital models on the withheld epochs."""

import json
from concurrent.futures import ProcessPoolExecutor
import numpy as np
from kepler_paired_large import out, control_job


def predict(c, injected_flux_ratio=None):
    import pandoramoon as pandora
    from pandoramoon.search import model_flux
    from exomoons import gauntlet2, search

    g = c["g"]
    full, lc, priors, _, _ = gauntlet2.window_likelihood(c, wide=False)
    epoch = np.rint((lc["time"] - g["T0"]) / g["P"]).astype(int)
    observed = np.unique(
        epoch[np.abs(lc["time"] - (g["T0"] + epoch * g["P"])) < g["T14"] / 2]
    )
    kept = c["keep"]
    cad = c["lcd"].cadence_s[kept]
    sector = c["lcd"].sector[kept]
    from exomoons import depthfit

    align, summary = gauntlet2.shrunk_alignment(c["trans"], c["row"], g["T14"])
    aligned = dict(lc, time=align(lc["time"]))
    joint_like = search.planet_likelihood(
        aligned, cad, sector, g["P"], depth_tau=depthfit.group_taus(c["lcd"], kept)
    )
    joint = search.detect_screen(joint_like, priors, need="dlnz")
    result = dict(alignment=summary, aligned_free_depth_lnB=float(joint["dlnz"]))
    if injected_flux_ratio is not None:
        best = c["extra"]["det_best"]["moon"]
        planet = model_flux(full, dict(best, r_moon=0.0, M_moon=0.0))
        # Compare the injected and fitted moon perturbations on observed cadences.
        weight = np.sqrt(full.inv_var)
        truth = weight * (injected_flux_ratio(lc["time"], cad[lc["in_window"]]) - 1)

        def similarity(offset):
            shifted = dict(best, tau_moon=(best["tau_moon"] + offset) % 1)
            template = weight * (model_flux(full, shifted) / planet - 1)
            norm = np.linalg.norm(truth) * np.linalg.norm(template)
            return float(np.dot(truth, template) / norm) if norm > 0 else None

        result["template_cosine"] = similarity(0.0)
        scores = [similarity(j / 100) for j in range(1, 100)]
        finite = [v for v in scores if v is not None]
        if finite and result["template_cosine"] is not None:
            result["phase_offsets_better"] = sum(
                v > result["template_cosine"] for v in finite
            )
            result["phase_offsets_tested"] = len(finite)
    if len(observed) < 4:
        return dict(result, status="too few covered transits")
    scores = []
    for group in (0, 1):
        train = np.isin(epoch, observed[group::2])
        test = np.isin(epoch, observed[1 - group :: 2])
        like = search.planet_likelihood(lc, cad, sector, g["P"], sel=train)
        from exomoons.pandora_adapter import detect
        best = detect(like, priors, recall=0.95, threads=1, seed=421)["best"]
        valid = search.planet_likelihood(lc, cad, sector, g["P"], sel=test)
        planet = model_flux(valid, best["planet"])
        moon = model_flux(valid, best["moon"])
        scores.append(
            float(
                np.sum(
                    valid.inv_var
                    * ((valid.data - planet) ** 2 - (valid.data - moon) ** 2)
                )
            )
        )
    return dict(result, status="tested", held_out_delta_chi2=scores)


def replay_injection(args, original):
    from exomoons import inject, search, vet
    from exomoons.physics import M_EARTH
    import pandas as pd

    pid, radius, frac, seed, _, _ = args
    saved = json.loads(
        (search.OUT / search.safe_name(pid) / "summary.json").read_text()
    )["row"]
    g = {k[2:]: v for k, v in saved.items() if k.startswith("g_")}
    factor, injection = inject.moon_factor(
        g,
        saved["rs"],
        saved["ms"],
        saved["mp_used_me"] * M_EARTH,
        radius,
        frac,
        np.random.default_rng(seed),
    )
    search._init()
    star = search.star_setup(int(saved["tic"]), inject=factor)
    p = star["pl"][star["pl"].pid == pid].iloc[0]
    fit, why = star["fits"][pid]
    if why != "ok":
        raise ValueError(why)
    keep, note = search.planet_keep(pid, star)
    row, trans, _, extra = search.analyse_planet(p, fit, star["lcd"], keep, note)
    if not np.isclose(row["dlnz"], original["dlnz"]):
        raise ValueError("First-look replay differs from saved injection")
    return (
        dict(
            p=p,
            g=fit,
            lcd=star["lcd"],
            keep=keep,
            row=row,
            extra=extra,
            trans=pd.DataFrame(trans) if trans else vet._transits("__none__"),
        ),
        factor,
        (g, saved, injection),
    )


def predict_injection(args, original):
    context, factor, _ = replay_injection(args, original)
    return predict(context, injected_flux_ratio=factor)


def one(item):
    i, (kind, args) = item
    path = out / f"trial_{i:03}.json"
    original = json.loads(path.read_text())
    if not (original.get("dlnz") is not None and original["dlnz"] >= 3):
        return
    if kind == "moon":
        result = dict(diagnostic=predict_injection(args, original))
    else:
        result = control_job(args, diagnostic=predict)
    if "diagnostic" not in result:
        raise RuntimeError(result.get("why", "Missing diagnostic"))
    (out / f"prediction_{i:03}.json").write_text(json.dumps(result["diagnostic"]))


if __name__ == "__main__":
    with ProcessPoolExecutor(4) as pool:
        list(
            pool.map(
                one,
                enumerate(json.loads((out / "protocol.json").read_text())["trials"]),
            )
        )
