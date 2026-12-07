"""Audit the quarter-depth veto on the crossed-grid injections and pilot controls."""

import json
from concurrent.futures import ProcessPoolExecutor, as_completed
from functools import partial

from kepler_crossed_grid import grid, save
from kepler_paired_large import control_job, out
from kepler_paired_prediction import replay_injection

import numpy as np
from exomoons import depthfit, search

DEPTH_FLAG = "Pandora signal gone with a free transit depth per sector"
audit = out / "depth_replay"


def marginal_groups(like, params):
    _, s2, s1 = depthfit._sums(like, depthfit._model_flux0(like, params))
    dep = like.depth
    scores = []
    for x, y, p1, p2, tail in zip(s2, s1, dep["prec"], dep["prec2"], dep["f2"]):
        core = -0.5 * depthfit._term(x, y, p1)
        if tail > 0:
            wide = -0.5 * depthfit._term(x, y, p2)
            core = np.logaddexp(np.log1p(-tail) + core, np.log(tail) + wide)
        scores.append(core)
    np.testing.assert_allclose(
        sum(scores) - like.chi2_flat / 2, depthfit.loglike(like, params)
    )
    return np.array(scores)


def injected_dips(like, geometry):
    from pandoramoon import pandora_flux
    from exomoons.physics import M_EARTH, R_EARTH, R_SUN

    fit, saved, injection = geometry
    star_radius = saved["rs"] * R_SUN
    planet = (
        fit["u1"],
        fit["u2"],
        star_radius,
        fit["P"],
        fit["aR"],
        fit["k"],
        fit["b"],
        0.0,
        0.0,
        fit["T0"],
        0.0,
        saved["mp_used_me"] * M_EARTH,
    )
    orbit = (
        injection["per_moon_d"],
        injection["tau"],
        injection["Omega"],
        injection["i_moon"],
        0.0,
        0.0,
        injection["M_moon_me"] * M_EARTH,
    )
    settings = (fit["P"], like.supersampling_factor, 0.0, 1.0, like.time)
    _, _, total = pandora_flux(
        *planet, injection["r_moon_re"] * R_EARTH / star_radius, *orbit, *settings
    )
    _, _, wobble = pandora_flux(*planet, 0.0, *orbit, *settings)
    return total / wobble - 1


def dip_match(like, best, injected):
    weight = np.sqrt(like.inv_var)
    truth = weight * injected
    truth_norm = np.linalg.norm(truth)

    def cosine(phase_offset):
        orbit = dict(best, tau_moon=(best["tau_moon"] + phase_offset) % 1)
        flux = depthfit._model_flux0(like, orbit)
        wobble = depthfit._model_flux0(like, dict(orbit, r_moon=0.0))
        template = weight * (flux / wobble - 1)
        norm = truth_norm * np.linalg.norm(template)
        return float(np.dot(truth, template) / norm) if norm > 0 else None

    actual = cosine(0.0)
    shifted = [cosine(j / 100) for j in range(1, 100)]
    return dict(
        injected_dip_snr=float(truth_norm),
        dip_cosine=actual,
        phase_offsets_better=sum(s > actual for s in shifted if s is not None)
        if actual is not None
        else None,
    )


def measure(context, expected, geometry=None):
    from exomoons.vet import PLANET_EDGE

    lcd, keep, fit = context["lcd"], context["keep"], context["g"]
    cad, sector = lcd.cadence_s[keep], lcd.sector[keep]
    taus = depthfit.group_taus(lcd, keep)
    wide = PLANET_EDGE in " | ".join(context["extra"].get("det_warnings", []))
    row, lc, det, _ = search.analyse_planet(
        context["p"],
        fit,
        lcd,
        keep,
        [],
        pandora_only=True,
        depth_tau=taus,
        wide_priors=wide,
    )
    prior_record = json.loads(expected["record"])
    np.testing.assert_allclose(row["dlnz"], prior_record["dlnz_depth"])
    if row["candidate"] != prior_record["cand_depth"]:
        raise ValueError("Quarter-depth replay changed the screening verdict")
    like = search.planet_likelihood(lc, cad, sector, fit["P"], depth_tau=taus)
    first = context["extra"]["det_best"]
    planet = depthfit._model_flux0(like, first["planet"])
    moon = depthfit._model_flux0(like, first["moon"])
    groups = like.depth["grp"]
    fixed = np.bincount(
        groups,
        weights=0.5
        * like.inv_var
        * ((like.data - planet) ** 2 - (like.data - moon) ** 2),
    )
    free = marginal_groups(like, first["moon"]) - marginal_groups(like, first["planet"])
    refit = marginal_groups(like, det["best"]["moon"]) - marginal_groups(
        like, det["best"]["planet"]
    )
    planet_depth, _ = depthfit.depth_factors(like, planet)
    refit_planet_depth, _ = depthfit.depth_factors(
        like, depthfit._model_flux0(like, det["best"]["planet"])
    )
    quarters = [
        dict(
            group=label,
            fixed_gain=float(a),
            free_depth_gain=float(b),
            gain_removed_at_fixed_orbits=float(a - b),
            refitted_gain=float(c),
            planet_depth_factor=float(d),
            refitted_planet_depth_factor=float(e),
        )
        for label, a, b, c, d, e in zip(
            like.depth["labels"], fixed, free, refit, planet_depth, refit_planet_depth
        )
    ]
    match = {}
    if geometry is not None:
        truth = injected_dips(like, geometry)
        match = {
            name: dip_match(like, best, truth)
            for name, best in [
                ("first_look", first["moon"]),
                ("refit", det["best"]["moon"]),
            ]
        }
    return dict(
        first_lnB=expected["dlnz"],
        quarter_depth_lnB=row["dlnz"],
        quarter_depth_candidate=row["candidate"],
        dip_match=match,
        quarters=quarters,
    )


def cases():
    crossed = json.loads((grid / "protocol.json").read_text())
    for args, previous in crossed["cells"]:
        key = f"{args[0]}_{args[3]}_{args[1]}_{args[2]}"
        source = (
            grid / f"{key}.json"
            if previous is None
            else out / f"trial_{previous:03}.json"
        )
        trial = json.loads(source.read_text())
        if trial.get("flags_v2") == DEPTH_FLAG:
            yield key, "moon", args, trial
    plan = json.loads((out / "protocol.json").read_text())
    for index, (kind, args) in enumerate(plan["trials"]):
        if kind == "control":
            trial = json.loads((out / f"trial_{index:03}.json").read_text())
            if DEPTH_FLAG in trial.get("flags_v2", ""):
                yield f"control_{index:03}", kind, args, trial


def replay(key, kind, args, trial):
    path = audit / f"{key}.json"
    if kind == "moon":
        ctx, _, geometry = replay_injection(args, trial)
        result = measure(ctx, trial, geometry)
    else:
        replayed = control_job(args, diagnostic=partial(measure, expected=trial))
        if "diagnostic" not in replayed:
            raise ValueError(replayed.get("why", "Missing control diagnostic"))
        np.testing.assert_allclose(replayed["dlnz"], trial["dlnz"])
        result = replayed["diagnostic"]
    result.update(case=key, kind=kind, pid=trial["pid"])
    save(path, result)
    return result


def main():
    audit.mkdir(exist_ok=True)
    jobs = list(cases())
    with ProcessPoolExecutor(5) as pool:
        futures = []
        results = []
        for job in jobs:
            path = audit / f"{job[0]}.json"
            if path.exists():
                results.append(json.loads(path.read_text()))
            else:
                futures.append(pool.submit(replay, *job))
        for future in as_completed(futures):
            row = future.result()
            results.append(row)
            print(row["case"], row["first_lnB"], row["quarter_depth_lnB"], flush=True)
    save(audit / "results.json", sorted(results, key=lambda row: row["case"]))


if __name__ == "__main__":
    main()
