"""Pandora 2.1 evidence adapter for the repository's CPU searches.

Keep Pandora's likelihood, phase proposal, nested sampler and calibration presets.
Handle excluded prior volume, collapsed runs and uncertainty here so all screening
variants follow the same rules. No process-global changes to Pandora.
"""
import math
import time

import numpy as np
from pandoramoon import NestedSampler, nss, sampling
from pandoramoon import search as ps
from pandoramoon.constants import DAY, G


def _moon_model(like, priors):
    """Keep the original period density and omit only guaranteed contact orbits."""
    period = priors["per_moon"]
    if not isinstance(period, sampling.Uniform) or period.lo != 0:
        model = ps._Model(like, priors, "moon", "auto", 0.)
        if model.F_excluded:
            raise ValueError("unsupported omitted period prior")
        return model

    def bound(key, end):
        p = priors[key]
        return getattr(p, end) if isinstance(p, sampling.Prior) else float(p)

    # Kepler's third law at the smallest possible contact distance and
    # largest total mass. A nonzero eccentricity can only raise this floor.
    radius = bound("R_star", "lo") * (bound("r_planet", "lo") + bound("r_moon", "lo"))
    mass = bound("M_planet", "hi") + bound("M_moon", "hi")
    floor = 2 * math.pi * math.sqrt(radius**3 / (G * mass)) / DAY
    if not 0 < floor < period.hi:
        raise ValueError("moon period prior has no supported contact-free interval")
    proposal = dict(priors, per_moon=sampling.Uniform(floor, period.hi))
    model = ps._Model(like, proposal, "moon", "auto", 0.)
    if not model.moon_phase:  # no phase transform, no analytic tail
        return ps._Model(like, priors, "moon", False, 0.)
    # sampling._theta uses D[21][4] to restrict proposal support and D[23]
    # for the *prior* density. Restore the original 1/Pmax before adding F.
    if (model.D[22] != period.kind or model.D[21][4] != floor
            or tuple(model.D[23]) != proposal["per_moon"].par()):
        raise RuntimeError("unsupported Pandora phase transform")
    model.D = (*model.D[:23], np.array(period.par()), *model.D[24:])
    model.spec["per_moon"] = period
    model.F_excluded = floor / period.hi
    return model


def full_sampler(like, priors, *, threads, verbose=False):
    """Use the same phase support and input exposure grid as the first look."""
    if getattr(like, "rho_cap", None) is not None or getattr(like, "depth", None) is not None:
        raise ValueError("full fits require a standard or GP likelihood")
    sampler = NestedSampler(like, priors, threads=threads, verbose=verbose,
                            moon_phase=False, supersampling=None)
    sampler.models["moon"] = _moon_model(like, priors)
    sampler._moon_phase = "auto"
    return sampler


def _combine(planet, moons, fraction, log_cap):
    """Linear mean over independent raw evidences, then restore the analytic tail.

    The conditional cap mass divides only the integrated (sampled) component.
    The excluded part has conditional probability F since period and density
    are independent and the planet likelihood depends on neither.
    """
    raw = np.array([m["logz"] for m in moons]) - planet["logz"] - log_cap
    total = np.logaddexp.reduce(raw)
    sampled = total - math.log(len(raw))
    log_b = float(np.logaddexp(sampled, math.log(fraction))) if fraction else float(sampled)
    # Delta method. The same planet measurement occurs in every ratio.
    # The tail has no planet uncertainty in B. Keep observed run dispersion
    # separate because missed modes invalidate within-run error estimates.
    weights = np.exp(raw - total)
    var = planet["logzerr"]**2 + sum((w*m["logzerr"])**2 for w, m in zip(weights, moons))
    return log_b, math.exp(sampled-log_b) * math.sqrt(var), float(np.ptp(raw))


def _runs(planet, draw, repeats, log_cap):
    """Compare raw estimates to the planet before adding the excluded tail."""
    attempts = [draw(j) for j in range(repeats)]
    for retry in range(ps.RETRY_MAX + 1):
        accepted = [m for m in attempts if m["logz"] - log_cap - planet["logz"] >= ps.RETRY_BELOW]
        if len(accepted) >= repeats:
            return attempts, accepted
        if retry < ps.RETRY_MAX:
            attempts.append(draw(len(attempts)))
    raise RuntimeError("Pandora moon sampler repeatedly collapsed before the analytic tail correction")


def detect(likelihood, priors, *, recall=0.95, threads=1, seed=1):
    """First look for a single CPU worker. Report every raw moon evidence."""
    if threads != 1:
        raise ValueError("parallelize across targets, use threads=1 per first look")
    start, cpu = time.perf_counter(), time.process_time()
    st = dict(ps.RECALL_PRESETS[recall], threshold=float(ps._DET["threshold"]),
              recall=recall, jack_min=ps.JACK_MIN, threads=1)
    mp = ps._Model(likelihood, priors, "planet", False, 0.)
    mm = _moon_model(likelihood, priors)
    log_cap = 0.
    if getattr(likelihood, "rho_cap", None) is not None:
        from .gauntlet2 import cap_prior_mass, _loglike_cap
        if mm.ll is not _loglike_cap:
            raise RuntimeError("density cap likelihood missing")
        log_cap = math.log(cap_prior_mass(priors, likelihood.rho_cap))

    def run(model, sd):
        r = nss.run(model.ll, model.ndim, wrapped=model.wrapped, seed=sd, dirs="pairs",
                    nlive=st["nlive_" + model.model], nsteps=st["nsteps_" + model.model],
                    kpair=4, data=model.D)
        if not math.isfinite(r["logz"]) or not math.isfinite(r["logzerr"]):
            raise RuntimeError("nonfinite nested sampling result")
        return r

    planet = run(mp, seed)
    attempts, moons = _runs(planet, lambda j: run(mm, seed + 7 + 101*j), st["repeats"], log_cap)
    dl, error, spread = _combine(planet, moons, mm.F_excluded, log_cap)
    best = max(moons, key=lambda r: r["logz"])
    bp = ps._best_params(mp, planet["dead_u"], planet["dead_L"])
    bm = ps._best_params(mm, best["dead_u"], best["dead_L"])
    jk = ps.epoch_jackknife(likelihood, bm, bp)
    samples = mm.to_params(best["samples_u"])
    names = mm.paramnames()
    col = dict(zip(names, samples.T))
    if "M_moon" in col and "M_planet" in col:
        col["M_moon/M_planet"] = col["M_moon"] / col["M_planet"]
    summary = {k: tuple(map(float, np.percentile(col[k], [50, 16, 84])))
               for k in ("per_moon", "r_moon", "i_moon", "M_moon/M_planet") if k in col}
    warnings = sampling.edge_warnings(mp.spec, mp.paramnames(), mp.to_params(planet["samples_u"]), "planet only")
    warnings += sampling.edge_warnings(mm.spec, names, samples, "planet + moon", moon=True)
    interesting = dl > st["threshold"]
    if not jk["passed"] and (interesting or len(jk["epochs"]) < 2):
        warnings.append("epoch jackknife failed or untestable")
    retries = len(attempts) - len(moons)
    if retries:
        warnings.append(f"replaced {retries} collapsed moon runs")
    return dict(dlnz=dl, dlnz_err=error, moon_run_spread=spread, cap_ln_prior_mass=log_cap,
                logz_planet=planet["logz"], logz_moon=planet["logz"] + dl,
                logz_moon_runs=[r["logz"] for r in attempts], interesting=interesting,
                candidate=bool(interesting and jk["passed"]), jackknife=jk, warnings=warnings,
                best=dict(moon=bm, planet=bp), moon=summary, settings=st, retries=retries,
                calls=sum(r["ncall"] for r in [planet, *attempts]),
                cpu=time.process_time()-cpu, wall=time.perf_counter()-start)


def detect_screen(like, priors, *, seed, need, min_dlnz, single_epoch, median, margin,
                  runs, recall):
    """Use identical refinement budgets on both sides of the decision boundary."""
    def sample(sd, budget):
        d = detect(like, priors, seed=sd, recall=budget)
        if single_epoch:
            d = single_epoch(d)
        return d

    first = sample(seed, 0.95)
    cut = min_dlnz if need == "dlnz" else first["settings"]["threshold"]
    if not median or abs(first["dlnz"] - cut) >= margin:
        return dict(first, retried=False)
    if runs < 1 or runs % 2 == 0:
        raise ValueError("screening needs a positive odd number of runs")
    results = sorted((sample(seed+100+1000*j, recall) for j in range(runs)), key=lambda d: d["dlnz"])
    votes = sum(bool(r["candidate"]) for r in results)
    scores = [float(r["dlnz"]) for r in results]
    return dict(results[runs//2], retried=True, dlnz_runs=scores, median_of=runs,
                candidate_votes=votes, candidate=votes > runs//2, seed_spread=max(scores)-min(scores),
                wall=first["wall"] + sum(r["wall"] for r in results),
                cpu=first["cpu"] + sum(r["cpu"] for r in results),
                calls=first["calls"] + sum(r["calls"] for r in results))
