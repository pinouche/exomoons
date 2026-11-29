# Review of Pandora 2.1 (pandoramoon), 29 Nov 2026

Read: `search.py` (priors, `prepare_lightcurve`, `detect`, jackknife), `settings.cfg`, `pandora.py`, `kernel.py`
(moon setup, orbit, culling, flux combination), `grids.py` (barycentre motion), `ellipse.py` (moon orbit),
`eclipse.py` (planet-moon overlap), `likelihood.py`, and the interface of `gp.py`. Every suspected issue was
tested numerically with the scripts in this folder (`uv run python -I pandora_review/<script>.py`).

## Confirmed

1. **False moon candidates on variable stars from the default detrending** (most important).
   `prepare_lightcurve` (wotan biweight, window 4 T14, transit mask 1 T14) leaves residuals across the masked
   transit when the star varies on day time scales. The red-noise factor beta is measured away from the transits
   and does not capture them, and `detect`'s threshold (ln B > 3) was calibrated on white noise.
   Synthetic planet-only light curves, 2-min cadence, 12 transits, star varying by 1500 + 700 ppm at 4.3 and 1.7 d
   (`pandora_var_control.py`, `pandora_gp_test.py`), ln B for three noise seeds:

   | Same planet, no moon | ln B | flagged as candidate |
   |---|---|---|
   | white noise only | -1.5, -0.8, -4.2 | 0 of 3 |
   | variability divided out with the true trend | -1.3, -1.3, -3.0 | 0 of 3 |
   | variability, default detrending (beta 3.3) | +7.5, +3.8, +18.7 | 3 of 3 |
   | variability, window 2 T14 | +0.1, +109.3, -1.7 | 1 of 3 |
   | variability, Pandora's simultaneous GP (`Likelihood(gp=GP.fit(...))`) | -2.6, -2.8, +2.1 | 0 of 3 |

   Fix: use the GP mode for any star with visible variability, or calibrate the threshold per star with
   planet-only injections into its own light curve. Both are now part of this project's screening. The GP rerun
   (`vet._gp_detect`, one SHO term fitted outside the transit and moon windows) kept 26 of 30 injected moons that
   the default test had recovered in Kepler cool-giant light curves: all 24 of 2-6 Earth radii, 2 of 6 of 1 Earth
   radius (`results_kepler/gp_test_injections.csv`).

2. **The moon's mass prior ignores its size.** `M_moon ~ U(0, 0.5 M_planet)` and `r_moon ~ U(0.1, 0.7) r_planet`
   are independent: 23-26 % of the prior volume implies moon densities above 20 g/cm3 and 7-9 % above
   100 g/cm3 (`pandora_review_tests.py`). This is what lets the planet's own transit-timing variations earn huge
   Bayes factors (full TESS archive: HD 332231 b, ln B 987 with 25 Earth masses inside 1 Earth radius). Fix: bound
   the density (Kipping et al. 2022 reject rho_moon > 20 g/cm3) or sample the moon's density instead of its mass.

3. **The planet-mass estimate jumps 6.6x at 8 Earth radii.** `planet_mass_estimate` gives 48 Earth masses at
   7.9 R_earth and a Jupiter mass (318) from 8.0 R_earth up. Chen & Kipping's Neptunian branch, which it uses below
   8 R_earth, runs to about 14 R_earth (0.41 Jupiter masses). Sub-Saturns therefore get 2-6x too much mass,
   which widens the moon-mass prior and the Hill sphere. Fix: a continuous relation up to the Jovian branch.

4. **The fit windows assume a solar-mass star.** `prepare_lightcurve` calls `moon_reach(per_bary, priors=...)`
   without the stellar mass (the priors do not carry it), so the windows are 26 % too narrow around a 0.5 M_sun
   star and 49 % around a 0.3 M_sun star; moons on the widest orbits allowed by the prior fall outside the data.
   Fix: pass `M_star` (this project's GP rerun does).

5. **No Roche limit, only a contact check** (`_moon_setup`: a_moon > r_planet + r_moon). Small in prior volume
   (0.3-2.6 % of the moon-period prior between 1.3 and 2 planet radii), but such moons overlap the planet's disk
   and can stand in for changes of the planet's own transit depth or shape. Fix: a Roche-limit bound.

## Checked and found sound

Moon orbit projection and the planet's reflex motion (`ellipse`), the eccentric-planet duration factor and the
epoch bookkeeping of the barycentre (`x_bary_grid`), the Hill radius staying consistent under the free a/R* prior,
the restriction of the node angle to 0-180 deg (equivalent to a half-period phase shift), the union of planet and
moon disks with the limb-darkened overlap (documented error below ~1 ppm), the Gaussian likelihood and
supersampling, the averaging of repeated moon runs and the retry rule (only runs 15 nats below the planet run are
dropped), and the planet-only treatment of excluded short moon periods.

## Suspected, tested, not confirmed

- The impact-parameter prior b <= 1 does not make grazing planets look like moons: a grazing planet without a moon
  (b = 1.02) gave ln B -0.9 with that prior and -0.7 with b <= 1.3.
- The 1 T14 transit mask is not what creates false moons: widening it to 1.5 T14 raised ln B (a longer gap for the
  trend to bridge), on cadences of 2 and 30 min, with and without timing variations (`pandora_mask_test.py`).

## Design choices worth knowing

- The epoch jackknife compares chi^2 at the two best fits without refitting; this project adds refits without the
  strongest one and two transits.
- The moon inclination prior is uniform in angle, not isotropic (uniform in cos i).
- The detrending does not mask the moon zone, so a moon's own dips are partly absorbed by the trend (a trade-off
  covered by Pandora's detrending study).
- `dlnz_err` reports the error of the best moon run, not of the average of the runs.
- `x_bary_grid` returns NaN for a/R* < 1 (`arcsin(1/a)`); only relevant for ultra-short periods.
