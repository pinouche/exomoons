# Kepler-324 d orbital diagnosis

## What does the published system establish?

### Takeaway

Kepler-324 d is the 34.2-day transiting member of a four-planet system. Its large timing excursions accompany anticorrelated variations of Kepler-324 c, the 51.8-day planet near the 3:2 period ratio.

### Cited Findings

- K01831.03, KIC 11601584 and Kepler-324 d identify the same confirmed planet. The orbital order is b (4.39 d), e (13.98 d), d (34.21 d), c (51.81 d). The adopted stellar mass and radius in the search are 0.844 solar masses and 0.826 solar radii. The catalog DR25 planet radius is 1.10 Earth radii. [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-324) · [Local inputs and saved search](../../results_kepler2_rerun/search/KOI-1831.03/summary.json#L2)
- Holczer et al. tabulate 28 d transit times, robust scatter 166.22 min and median formal uncertainty 22.71 min. Their polynomial description of 25 usable events has an approximate 230 min amplitude. Ofir et al. 2018 explicitly discuss the anticorrelation between c and d. Jontof-Hutter et al. 2021 Table 8 gives chi-squared 502.8 across 353 timings for the four-planet solution and 722.1 when d's mass is fixed at zero. This dynamical comparison bears on d's perturbation of its neighbors. [Holczer et al.](https://arxiv.org/abs/1606.01744) · [Holczer tables, filtered by target](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F225%2F9&KOI=1831.01..1831.04&-out.max=unlimited) · [Ofir et al. 2018](https://doi.org/10.3847/1538-4365/aa9f2b) · [Jontof-Hutter et al. 2021 Tables 8 and 14](https://arxiv.org/pdf/2101.01202)
- Jontof-Hutter et al. 2021 infer 2.23 (+0.50/−0.84) Earth masses and 1.13±0.05 Earth radii for d. The simplified four-planet photodynamical model of Ofir, Yoffe & Aharonson 2025 infers 1.26 (+0.35/−0.24) Earth masses and 1.531 (+0.013/−0.009) Earth radii for d, and 6.2 (+1.7/−1.2) Earth masses for c. These dynamical masses depend on the fit, and the 2025 analysis uses a low-eccentricity and coplanar TTVFaster approximation. [2021 study](https://arxiv.org/pdf/2101.01202) · [2025 study, Secs. II and IV.2.13](https://arxiv.org/html/2410.11401v1#S4.SS2.SSS13)
- The catalog periods give 1/|3/P_c − 2/P_d| ≈ 1768 d. Plausible choices of reference periods change this number because the timing is strong and the Kepler baseline covers less than one beat. [DR25 inputs](../../results_kepler2_rerun/planets.csv#L4395) · [Near-resonant TTV physics](https://doi.org/10.1088/0004-637X/761/2/122) · [Comparison of period solutions](../Kepler%20324%20d%20exomoon/literature.md#what-does-published-transit-timing-establish)

### Inferences

- A close satellite would contribute to the total mass inferred from the perturbations of c to leading order. The nominal joint fit has total mass 2.588 Earth masses, near the upper end of the quoted 2021 interval and above the 2025 interval. This is a prior consistency check using measurements from the same Kepler mission. [Saved mode](../../results_corrected/kepler/cases/store/real_KOI-1831.03/detect.json) · [2021 mass](https://arxiv.org/pdf/2101.01202) · [2025 mass](https://arxiv.org/html/2410.11401v1#S4.SS2.SSS13)
- At one observation per planetary orbit, phase aliasing is possible. The saved 5.691676-day moon period advances 6.01022 cycles or 3.68° of wrapped phase per d transit, corresponding to a nominal alias period around 3347 d. Its substantial impact on depth can still come from the nearly grazing chord. The 4.90186-day marginal median individually has a ~1600-day alias. It is not the period of the joint optimum or necessarily a posterior density peak, so this arithmetic does not assign a physical origin to the published c–d timing signal. [Saved mode and marginal medians](../../results_kepler2_rerun/search/KOI-1831.03/summary.json#L73) · [Kipping alias theory](https://arxiv.org/abs/2012.00764)

### Gaps

- The cited planetary models are fits to Kepler data. This work does not provide an independent d transit time series or compare the full posterior of a four-planet-plus-moon model.

## Is the nominal moon outside the Hill sphere?

### Takeaway

The report's 1.238 Hill radii use a stellar orbital radius and host mass from mutually incompatible solutions. A circular orbit consistent with the adopted star and observed period gives approximately 0.50 Hill radii using only the planet's mass, or 0.44 using the total binary mass. These scales do not settle stability at the fitted inclination and mass ratio.

### Cited Findings

- The same maximum-likelihood point appears in the original nested-sampling summary and corrected candidate detection. It gives P_bary = 34.208229 d, P_m = 5.691676 d, a_bary/Rstar = 24.76109, Rstar = 4.779810694×10⁸ m, b_bary = 0.99872, M_p = 1.692184 Earth masses, M_m = 0.895857 Earth masses, R_p = 1.496 Earth radii, R_m = 0.6453 Earth radii, and q = 0.529409. The relative circular two-body separation, from [G(M_p+M_m)(P_m/2π)²]^(1/3), is 184,876 km. [Corrected saved point](../../results_corrected/kepler/cases/store/real_KOI-1831.03/detect.json) · [Original saved point](../../results_kepler2_rerun/search/KOI-1831.03/summary.json#L90)
- Frozen report generator computes the circular two-body a_m using total inner mass, then sets a_p = a_bary × Rstar and R_H = a_p [M_p/(3 Mstar)]^(1/3), with Mstar supplied externally by the catalog. Here the fitted orbital scale is 0.0791143 au. The denominator is 149,282 km and ratio is 1.23843064 exactly. This operation is distinct from the numerical prograde cutoff (0.4895) and the threshold used by the search. [Frozen calculator lines 42–71](../../results_corrected/code/scripts/c3_survivors.py#L42) · [Corrected candidate row](../../results_corrected/report/candidates.csv#L7)
- At the same outer period, a_p = 0.0791143 au implies a dynamical star mass of 0.05644 solar masses in the circular model. Using the catalog 0.844 solar masses gives a_p = 0.194913 au. The implied circular stellar density from a_bary/Rstar is 0.245 g/cm³, compared with about 2.11 g/cm³ from the catalog stellar mass and radius. The global transit template has a/Rstar = 52.294, planet-only maximum has 57.378, and the moon maximum has 24.761. The shallow, nearly grazing moon solution thus changes the inferred outer transit geometry strongly. [Saved first-look geometries](../../results_kepler2_rerun/search/KOI-1831.03/summary.json#L30) · [Stellar catalog](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-324) · [Circular transit-density relation](https://doi.org/10.1086/346105)
- The host-consistent Hill radius is 367,784 km if using nominal primary mass alone (a_m/R_H = 0.50267) and 423,742 km if using the planet+moon total mass (0.43629). Using total mass with the report's orbital size gives 171,995 km and 1.07489, so most of the discrepancy is driven by the outer orbital size. Using actual dynamical mass estimates as alternative *total* masses yields R_H ≈333,350 km for 1.26 Earth masses and ≈403,223 km for 2.23 Earth masses. Comparing the same fixed 184,876 km against these scales gives ratios 0.555 and 0.458. The latter is a sensitivity illustration. If the masses are adjusted while holding P_m fixed, the separation changes as the same cube root as the Hill radius. [Frozen mass and geometry](../../results_corrected/kepler/cases/store/real_KOI-1831.03/detect.json) · [Published mass models](https://arxiv.org/pdf/2101.01202) · [Photodynamical fit](https://arxiv.org/html/2410.11401v1#S4.SS2.SSS13)
- For a circular host and planet+moon total mass in both expressions, a_m/R_H ≈ [3(P_m/P_bary)²]^(1/3). The formal full-Hill crossing corresponds to P_bary/√3 ≈19.75 d. The Domingos et al. 2006 circular coplanar restricted-body limits (0.4895 prograde and 0.9309 retrograde) would give periods 6.76 d and 17.74 d. These are comparison scales. Rosario-Franco et al. 2020 find a more conservative prograde limit near 0.40 R_H in their sampled systems, which gives 5.00 d on this scale. The full Hill radius is not a general stability boundary for such a high mutual inclination and substantial secondary. [Domingos et al. 2006](https://doi.org/10.1111/j.1365-2966.2006.11104.x) · [Rosario-Franco et al. 2020](https://arxiv.org/abs/2005.06521) · [Inclined hierarchical-system simulations](https://doi.org/10.1093/mnras/staf131)
- The installed Pandora 2.1 kernel infers Mstar from its free a_bary, fitted Rstar and period and then uses primary mass in R_H. The a_bary scale cancels from the fraction in that implementation, which yields 0.50268 for this point and passes its configured full-sphere threshold 1.0. The independent prior P_m ≤ 0.19 P_bary comes from the approximate prograde period limit for a low-mass moon. It is not a high-q, high-inclination dynamical calculation. The freeze pins Pandora 2.1. [Frozen package dependency](../../results_corrected/code/pyproject.toml#L20) · [Installed kernel](../../.venv/lib/python3.12/site-packages/pandoramoon/kernel.py#L157) · [Installed model defaults](../../.venv/lib/python3.12/site-packages/pandoramoon/settings.cfg#L8) · [Installed prior defaults](../../.venv/lib/python3.12/site-packages/pandoramoon/settings.cfg#L201)
- The report's mass-cap flag is triggered by q ≥ 0.49. Pandora 2.1 constructs the absolute mass prior as 0–0.5 times the *input* planet mass, 2.134333 Earth masses here. The actual upper bound is 1.067167 Earth masses, so 0.895857 is 84% of it. The primary also varies. Thus q = 0.529 is a large companion and crosses the report's q threshold, but the claimed prior saturation is not a literal interpretation of the sampled prior. [Report heuristic](../../results_corrected/code/scripts/c3_survivors.py#L70) · [Configured mass center](../../results_kepler2_rerun/search/KOI-1831.03/summary.json#L46) · [Actual Pandora prior](../../.venv/lib/python3.12/site-packages/pandoramoon/search.py#L98)
- The model point implies 18.38 g/cm³ for the moon and 2.79 g/cm³ for the planet. An ordinary pure-iron mass-radius reference gives about 0.79 Earth radii at 0.896 Earth masses, versus the fitted 0.645. The reported candidate's 20 g/cm³ ceiling admits this mode. Its nominal geometric area is 74 ppm before exposure smearing, stellar surface brightness and chord geometry. [Frozen density calculator](../../results_corrected/code/scripts/c3_survivors.py#L42) · [Zeng et al. solid-planet mass–radius curves](https://doi.org/10.3847/1538-4357/ab7379) · [Fixed-parameter disk replay](../Kepler%20324%20d%20exomoon/pipeline.md#what-physical-signal-does-the-best-unconstrained-mode-use)

### Inferences

- With a circular host and the correct scale, the outer speed is 61.99 km/s, compared with the light-curve mode's effective speed 25.16 km/s. The fitted planet's reflex displacement is at most 63,997 km = a_m M_m/(M_p+M_m), which gives a maximum timing scale of 17.2 min on the host-consistent orbit or 42.4 min using the saved effective speed. A circular coplanar prograde orbit at 0.4895 Hill radii would give at most 19.3 min for that mass fraction and total mass. Even assigning the entire 0.4895 Hill distance to the timed planet's displacement gives only ~56 min for this mass budget. These values are far below the observed hours-scale timing excursion and say nothing about the possible detectability of smaller residual timing variations. [Reflex timing physics](https://doi.org/10.1111/j.1365-2966.2008.13999.x) · [Holczer timing variability](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F225%2F9&KOI=1831.03&-out.max=unlimited)
- A circular solution has a clear geometry mismatch with the measured star. An eccentric reinterpretation that attributes the 0.245/2.11 density ratio entirely to transit speed would need e ≳0.62 even for a transit at apoapsis, via g ≈ (ρ_circ/ρ_star)^(1/3) and g_min = √[(1−e)/(1+e)]. Kepler-324 d's radius would then range ~0.075–0.315 au and overlap the semimajor axes of e and c. This is a conditional speed-equivalence diagnostic. The nominal fit is circular, with errors on the inferred geometry entangled with timing and depth. [Photoeccentric approximation](https://doi.org/10.1088/0004-637X/799/1/17) · [System orbital periods](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-324)

### Gaps

- A geometry repaired by imposing the stellar mass and period changes the projected speed and must be refit to the photometry before any evidence can be attached to it. Ratios above are point estimates with deliberately different conventions. They are not posterior stability probabilities.
- The short toy integrations below test the nominal point under a specified reconstruction. They do not establish which competing satellite configurations would be stable or measurable.

## Is the host-consistent nominal reconstruction dynamically stable?

### Takeaway

A direct three-body experiment using the nominal satellite orientation and a circular outer orbit around the catalog star gives contact between the planet and moon in about 83–95 days. This is one illustrative reconstruction of the saved mode, not a population test or photometric refit.

### Cited Findings

- The Pandora model projects the moon into sky coordinates with `vector_x = cos(Omega) cos(Q) − sin(Omega) sin(Q) cos(i)` and `vector_y = sin(Omega) cos(Q) + cos(Omega) sin(Q) cos(i)`. It defines orbital phase `Q = 2π(t/P_m − tau_moon)` using the input times, and the circular barycentric transit center is `t0_bary + t0_bary_offset`. The fitted `i_moon = 4.304°` labels a near face-on sky projection. The transiting outer orbit is near edge-on, so the two angular momenta make a nearly right angle. This matters when comparing against the coplanar prograde stability scale. [Pandora paper](https://doi.org/10.1051/0004-6361/202243129) · [Installed projection equations](../../.venv/lib/python3.12/site-packages/pandoramoon/ellipse.py#L43) · [Installed barycentric transit position](../../.venv/lib/python3.12/site-packages/pandoramoon/grids.py#L42) · [Saved geometry](../../results_kepler2_rerun/search/KOI-1831.03/summary.json#L95)
- The experiment retained both nominal planet and satellite masses and radii, the fitted stellar radius, satellite period and phase, moon node and sky projection, outer period, and transit impact parameter. It imposed the catalog stellar mass, recalculated the outer semimajor axis and circular speed by Kepler's law, and built the initial circular osculating states at the fitted reference transit, preserving the respective barycenter relation for planet and moon. The outer track has positive x velocity and its initial sky y coordinate is b Rstar. The moon's z position and velocity follow `sin(i) sin(Q)` and its derivative, up to mirror symmetry. Both independent relative line-of-sight sign choices were checked. [Saved input point](../../results_corrected/kepler/cases/store/real_KOI-1831.03/detect.json) · [Archived stellar mass](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-324) · [Integrator documentation](https://docs.scipy.org/doc/scipy/reference/generated/scipy.integrate.DOP853.html)
- Initial mutual inclination and contact time are 87.888° and 94.5312 days for matching z signs, or 93.986° and 82.7899 days for opposite z signs. The event triggers at pair separation exactly R_p+R_m = 13,643.43 km, so it is a physical contact criterion for the adopted radii. Over accepted steps through contact, the largest instantaneous separations are about 0.901 and 0.820 nominal Hill radii. The two tolerance levels agree on contact time within 1.1×10⁻⁷ days. For both integrations at the tighter tolerance, relative energy drift stays below 3.3×10⁻¹⁴ and relative angular momentum drift below 1.6×10⁻¹⁵. [Reproduction below](#reproduction)
- The integration uses Newtonian point masses until contact, with no sibling planets, tides or figure terms. It tests proximity to collision at a single saved parameter mode under a particular host-consistent circular reconstruction. The approach is physically informative because a near-polar wide binary is subject to strong stellar perturbations, and the coplanar criterion does not address inclination-driven eccentricity growth. [Inclined system dynamics](https://doi.org/10.1093/mnras/staf131) · [Reproduction below](#reproduction)

### Inferences

- The report's physical skepticism remains warranted by independently checked geometry, density, and short-term dynamics, even though its particular Hill-denominator calculation is inconsistent. A stable satellite with different parameters would be a different model and needs independent support from the data.

### Gaps

- These integrations assume that the unconstrained projection parameters can specify circular osculating states at the reference transit once the speed is corrected. They do not simulate the other planets or refit the projected trajectory. They give no general constraint on moons that might be present under the survey's detection limit.

#### Reproduction

Run from the root with the repository's Python environment. Units are the reconstructed outer semimajor axis, its circular mean-motion time unit, and the total mass. The solver integrates the three mutual inverse-square accelerations. The printed energy and angular momentum drifts are the maximum over accepted solver time states before contact, normalizing each diagnostic to its initial norm.

```python
import json
from pathlib import Path

import numpy as np
from scipy.integrate import solve_ivp

path = Path("results_corrected/kepler/cases/store/real_KOI-1831.03/detect.json")
record = json.loads(path.read_text())
fit = record["det_best"]["moon"]
G, solar_mass, day = 6.674e-11, 1.989e30, 86400
star_mass = record["rec"]["ms"] * solar_mass
planet_mass, moon_mass = fit["M_planet"], fit["M_moon"]
binary_mass = planet_mass + moon_mass
total_mass = star_mass + binary_mass
mu = np.array([star_mass, planet_mass, moon_mass]) / total_mass

outer_period, moon_period = fit["per_bary"], fit["per_moon"]
outer_radius = (G * total_mass * (outer_period * day / (2 * np.pi)) ** 2) ** (1 / 3)
moon_radius = (G * binary_mass * (moon_period * day / (2 * np.pi)) ** 2) ** (1 / 3)
days_per_unit = outer_period / (2 * np.pi)
stellar_radius = fit["R_star"]
outer_y = fit["b_bary"] * stellar_radius / outer_radius
contact = (fit["r_planet"] + fit["r_moon"]) * stellar_radius / outer_radius
hill = (binary_mass / (3 * star_mass)) ** (1 / 3)

transit_center = fit["t0_bary"] + fit["t0_bary_offset"]
phase = 2 * np.pi * (transit_center / moon_period - fit["tau_moon"])
node, inc = np.radians([fit["Omega_moon"], fit["i_moon"]])
p_axis = np.array([np.cos(node), np.sin(node), 0])
q_axis = np.array([-np.sin(node) * np.cos(inc), np.cos(node) * np.cos(inc), np.sin(inc)])

def acceleration(time, state):
    xyz = state[:9].reshape(3, 3)
    separation = xyz[None, :, :] - xyz[:, None, :]
    distance_squared = np.sum(separation**2, axis=2)
    np.fill_diagonal(distance_squared, np.inf)
    accel = np.sum(mu[None, :, None] * separation / distance_squared[:, :, None] ** 1.5, axis=1)
    return np.concatenate([state[9:], accel.ravel()])

def touch(time, state):
    return np.linalg.norm(state[3:6] - state[6:9]) - contact

touch.terminal = True
touch.direction = -1

def center_of_mass_state(outer, inner):
    return np.stack([
        -binary_mass / total_mass * outer,
        star_mass / total_mass * outer - moon_mass / binary_mass * inner,
        star_mass / total_mass * outer + planet_mass / binary_mass * inner,
    ])

def conserved_quantities(trajectory):
    pos = trajectory[:9].T.reshape(-1, 3, 3)
    vel = trajectory[9:].T.reshape(-1, 3, 3)
    kinetic = 0.5 * np.sum(mu[None, :, None] * vel**2, axis=(1, 2))
    potential = sum(
        -mu[j] * mu[k] / np.linalg.norm(pos[:, j] - pos[:, k], axis=1)
        for j, k in [(0, 1), (0, 2), (1, 2)]
    )
    angular_momentum = np.sum(mu[None, :, None] * np.cross(pos, vel), axis=1)
    return kinetic + potential, angular_momentum

# Fix the outer z sign because simultaneous reflection preserves the dynamics.
r_outer = np.array([0, outer_y, np.sqrt(1 - outer_y**2)])
v_outer = np.array([1.0, 0, 0])
print(f"Contact separation = {contact * outer_radius / 1000:.3f} km")
for sign in [1, -1]:
    signed_q = q_axis * [1, 1, sign]
    r_inner = moon_radius / outer_radius * (p_axis * np.cos(phase) + signed_q * np.sin(phase))
    v_inner = moon_radius / outer_radius * outer_period / moon_period * (
        -p_axis * np.sin(phase) + signed_q * np.cos(phase)
    )
    normal_inner = np.cross(r_inner, v_inner)
    normal_outer = np.cross(r_outer, v_outer)
    normal_cosine = np.dot(normal_inner, normal_outer) / (
        np.linalg.norm(normal_inner) * np.linalg.norm(normal_outer)
    )
    mutual_inclination = np.degrees(np.arccos(np.clip(normal_cosine, -1, 1)))
    y0 = np.r_[center_of_mass_state(r_outer, r_inner).ravel(),
               center_of_mass_state(v_outer, v_inner).ravel()]
    for tolerance in [1e-10, 1e-12]:
        fit_trajectory = solve_ivp(
            acceleration, (0, 4 * 365.25 / days_per_unit), y0,
            method="DOP853", events=touch, max_step=0.03,
            rtol=tolerance, atol=tolerance * 0.01,
        )
        energy, angular_momentum = conserved_quantities(fit_trajectory.y)
        energy_drift = np.max(np.abs(energy - energy[0])) / abs(energy[0])
        momentum_drift = np.max(np.linalg.norm(angular_momentum - angular_momentum[0], axis=1)) / (
            np.linalg.norm(angular_momentum[0])
        )
        separation = np.linalg.norm(fit_trajectory.y[3:6] - fit_trajectory.y[6:9], axis=0)
        print(
            sign, f"{mutual_inclination:.6f} deg", tolerance,
            f"contact at {fit_trajectory.t_events[0][0] * days_per_unit:.8f} d",
            f"max a/R_H {separation.max() / hill:.6f}",
            f"relative energy drift {energy_drift:.3g}",
            f"relative angular-momentum drift {momentum_drift:.3g}",
        )
```
