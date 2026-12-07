"""Sensitivity of the full quarter-depth test to a literature-motivated mass range."""
from predict import concurrent, json, HERE, PID, depthfit, gauntlet2, search, vet, pandora
from exomoons.physics import M_EARTH, R_EARTH


def fit(clipped):
    context = vet._context(PID)
    g, lcd, keep = (context[k] for k in ("g", "lcd", "keep"))
    _, lc, priors, _, _ = gauntlet2.window_likelihood(context, wide=False)
    tau = depthfit.group_taus(lcd, keep)
    like = search.planet_likelihood(
        lc, lcd.cadence_s[keep], lcd.sector[keep], g["P"], depth_tau=tau
    )
    if clipped:
        priors["M_planet"] = pandora.Uniform(M_EARTH, 7.74 * M_EARTH)
        priors["M_moon"] = pandora.Uniform(0.0, 3.87 * M_EARTH)
    det = pandora.detect(like, priors, seed=421, threads=1, recall=0.95)
    moon = det["best"]["moon"]
    return dict(
        ln_bayes_factor=det["dlnz"], ln_bayes_factor_error=det["dlnz_err"],
        candidate=det["candidate"], jackknife=det["jackknife"],
        host_mass_prior_earth=[priors["M_planet"].lo/M_EARTH, priors["M_planet"].hi/M_EARTH],
        moon_mass_prior_upper_earth=priors["M_moon"].hi/M_EARTH,
        host_fit_mass_earth=moon["M_planet"]/M_EARTH,
        moon_fit_mass_earth=moon["M_moon"]/M_EARTH,
        moon_fit_radius_earth=moon["r_moon"]*moon["R_star"]/R_EARTH,
        moon_fit_period_d=moon["per_moon"], warnings=det["warnings"],
    )


if __name__ == "__main__":
    with concurrent.futures.ProcessPoolExecutor(2) as pool:
        futures = {pool.submit(fit, clipped): label for clipped, label in
                   [(False, "standard"), (True, "lower_mass_range")]}
        output = {}
        for future in concurrent.futures.as_completed(futures):
            label = futures[future]
            output[label] = future.result()
            target = HERE / "mass_prior.json"
            temporary = target.with_suffix(".tmp")
            temporary.write_text(json.dumps(output, indent=2) + "\n")
            temporary.replace(target)
            print(json.dumps({label: output[label]}), flush=True)
