# Independent checks of the moon-like signal

## Do planet-only controls and reductions independently corroborate the signal?

### Takeaway

The initial Kepler-359 d excess survives multiple reductions of the same photometry. Existing shifted controls are informative about the initial threshold but have no completed free-depth fit to compare directly against the real candidate. The controls also leave the Q4 depth at the nominal value.

### Cited Findings

- Archived log Bayes factors include the standard fit 8.36, wider-(a/R_\star)-prior fit 8.39, cosine detrending 8.87, SAP 7.89, simultaneous GP 6.44, aligned 9.55, aligned without its strongest epoch 5.19, dropping one epoch 5.14, dropping two 3.12 and wings-only −0.08. Width reruns are 8.40 and 5.75. These reuse the same Kepler observations and measure robustness to reductions, not independent data. The stacked orbital sampling effect (OSE) diagnostic gives SNR 1.08 and empirical FAP 0.402 with 492 controls. Only one of 16 saved individual transit fits was tagged good, so timing and duration measurements are weak locally. The published interplanetary TTV fits use different timing data and models. [Archived candidate table](../../results_kepler2_rerun/candidates.csv), [search output](../../results_kepler2_rerun/search/KOI-2092.03/summary.json), [individual transits](../../results_kepler2_rerun/search/KOI-2092.03/transits.csv)
- There are 20 unique shifted phases. The same seeds and phases were evaluated in a constant- and a depth-matched injection, so the two columns are paired, not 40 independent trials. All 20 in each variant have valid first-pass `ln B`. Constant-depth controls gave 2/20 with `ln B > 3` (maximum 6.09) and 0/20 Pandora candidates once the original jackknife was applied. Depth-matched controls gave 0/20 above 3 (maximum 1.73) and 0/20 candidates. No fake passed the prerequisite to run the subsequent free-depth or alignment tests. [Constant controls](../../results_kepler2_rerun/fpr_survivors_final.csv), [depth-matched controls](../../results_kepler2_rerun/fpr_depth_matched.csv), [driver and matching rule](../../scripts/planet_only_fpr.py)
- The depth-matched injections reproduced only quarters with a measured first-pass depth above three times its standard error. The saved matching list does not include Q4, so the trial fakes do not deliberately recreate a Q4-specific suppressed transit. The original sensor behavior still exists in the underlying flux at the shifted times. Even under ideal independent binomial trials, 0/20 has a one-sided 95% upper bound of about 14%. Repeated observations of one star and shifted placements weaken the formal interpretation. [Depth-matched controls](../../results_kepler2_rerun/fpr_depth_matched.csv), [driver and matching rule](../../scripts/planet_only_fpr.py)
- Quarter-depth alternatives span the best heavy-tailed calibration, ln B 4.05 and candidate false, and pure Gaussian, ln B 11.16 and candidate true. An alternative calibration discarding single-transit quarters also rejects (ln B 6.08). Profiling the mixture prior within its approximately 95% single-parameter limits, both tail-width endpoints pass (ln B 5.16 and 5.37), while both tail-fraction endpoints fail (ln B 7.44 and 7.74). The Gaussian is a markedly poorer population model (negative log likelihood higher by 376.46 over 4,199 calibration groups); the disagreement also occurs within the supported mixture family. [Default depth rerun](../../results_kepler2_rerun/depth_rerun_survivors.csv), [Gaussian](../../results_kepler2_rerun/depth_rerun_survivors_gauss.csv), [two-transit calibration](../../results_kepler2_rerun/depth_rerun_survivors_n2.csv), [prior calibration](../../results_kepler2_rerun/depth_prior_range.json), [tail width low](../../results_kepler2_rerun/depth_rerun_survivors_range_TAU_TAIL_lo.csv), [tail width high](../../results_kepler2_rerun/depth_rerun_survivors_range_TAU_TAIL_hi.csv), [tail fraction low](../../results_kepler2_rerun/depth_rerun_survivors_range_F_TAIL_lo.csv), [tail fraction high](../../results_kepler2_rerun/depth_rerun_survivors_range_F_TAIL_hi.csv)

### Inferences

- The evidence excess merits explaining, but a reduction-dependent, repeatability-dependent classification does not meet the bar for a moon candidate. None of the archived control sets show a test-equivalent false-alarm rate for the real free-depth/jackknife outcome.
- The apparent outside-transit and timing nondetections are useful checks, not exclusion limits for all possible moons.

### Gaps

- Archived null trials do not directly address whether externally constrained timing plus physically plausible quarter-depth anomalies mimic the candidate. A matched injection set with an explicit Q4-like shallow event and enough unique phases would be a different experiment.

## Does the solution predict genuinely excluded transits?

### Takeaway

One train/test direction improves held-out data and the other predicts them worse. The weak direction has losses well beyond Q4, so the failure cannot be assigned solely to two Q4 events.

### Cited Findings

- The new test assigned all cadences of each epoch together and split alternate chronological quarters with observed near-transit cadences between two training sets. Q4 is the first such quarter and falls in fold 0 by construction. The 16 observed epochs divide into 9 and 7. Quarters do not overlap. Pandora separately maximized planet-only and planet-plus-moon solutions on each training set, with the calibrated quarter depths marginalized for both hypotheses. Orbital parameters remained fixed while evaluating each against previously unseen flux windows. Held-out nuisance depths use the same calibration and are integrated with test data, not optimized as arbitrary amplitudes. Both directions use the archived whole-light-curve planet ephemeris for windows and prior centers, and share detrending and error calibration, therefore test photometric transits are excluded from model likelihood training but baseline/preprocessing is shared. These are point-estimate predictive score differences rather than posterior predictive Bayes factors. [Code](predict.py), [complete results](prediction.json)
- Training on nine epochs in Q4/6/8/10/12/14/17 yields ln B = 5.05 and scores the alternate seven epochs +9.52 in marginal test log likelihood and +20.40 in fixed-depth Δχ² (planet residual χ² minus moon residual χ²). Training on seven epochs in Q5/7/9/11/13/16 yields ln B = 3.22 and scores the alternate nine epochs −16.50 and −57.06 in the same quantities. Neither training fit passes Pandora's default repeated-transit check, with Δχ² outside the best transit 10.40 and 15.20 compared with required 18. [Complete results](prediction.json)
- The reverse direction scores Q4 epochs −8 and −7 by +7.93 and −19.86 fixed-depth Δχ² (net −11.93). The remaining test epochs still total −45.13, led by Q17 epoch +8 (−18.92) and Q14 epoch +5 (−14.60). The more favorable direction gains +16.86 in Q5 epoch −6 and +6.77 in Q7 epoch −4. Those two sum to +23.63 of its +20.40 net. The quarter map is the dominant quarter among nominal in-transit cadences. [Code](predict.py), [fixed-depth contribution sums](prediction.json)
- The point-fit lunar periods of the alternate halves are 12.77 and 13.44 days. The inferred lunar radii drop from the all-data first-look 2.03 Earth radii to 1.09 and 1.00 Earth radii. Point-fit masses rise from 0.158 to 3.43 and 5.03 Earth masses. Similar periods alone therefore fail to identify a coherent mass, radius and predictive transit geometry. [Complete results](prediction.json), [all-data fit](../../results_kepler2_rerun/search/KOI-2092.03/summary.json)

### Inferences

- A subset genuinely forecasts a few out-of-sample features. The instability in the opposite direction and sensitivity to a few events preclude treating the apparent lunar period as scientifically established.
- The comparison is stricter than summing improvement over the same epochs used to choose the orbit. Its small sample and point estimates can also miss real moons. In the earlier injection pilot, requiring both held-out directions to pass discarded a period-matched injection. [Injection pilot](../../results_kepler2_rerun/v2/paired_large/crossed_grid/trials.csv)

### Gaps

- This split does not establish a formal false-alarm probability. Shared global preprocessing, training point estimates, low signal-to-noise and the single split matter. Separate spacecraft photometry would progress beyond these correlated Kepler checks.

## Is the nominal photodynamic solution plausible for this planet?

### Takeaway

The best moon model moves the planet and star parameters substantially. Its purported companion would have a larger fitted radius than the planet in the joint fit and an exceptionally low bulk density. The published planet masses are below the preferred fitted host mass. Stability alone does not make the fitted orbit impossible.

### Cited Findings

- The nominal physical host mass prior center derives from the pipeline's mass-radius relation at the fitted 3.55 Earth radii, giving 12.34 Earth masses. The stored catalog field has 317.83 Earth masses from a mass-radius relation and is not the mass prior actually used by Pandora. The best-fit stored planet-plus-moon point uses 15.06 Earth masses and a planet radius 1.83 Earth radii (computed from radius ratio and model stellar radius, giving ~13.6 g/cm³). Best-fit moon is 2.03 Earth radii, 0.158 Earth masses, 0.103 g/cm³ and 12.93695 days. The raw `i_moon` is 145.17° in this forward model. The more general moon-mass/radius posterior should not be inferred from this point or from ratios of marginal medians. [Search output](../../results_kepler2_rerun/search/KOI-2092.03/summary.json), [project mass-prior implementation](../../src/exomoons/search.py)
- The best model has `a_bary/R_star=186.39` and effective `R_star=0.862 R_sun`. Kepler's law for that radius, the input star mass 1.107 Solar masses and planet period 77.087 days gives approximately 91.5. Pandora permits independent variation of scaled separation to absorb shape and eccentricity degeneracy, with a circular best-point orbit. The resulting scaled separation should be read as effective transit geometry, not an independent measurement of the planet's orbit. [Search output](../../results_kepler2_rerun/search/KOI-2092.03/summary.json), [Pandora API and methods](https://pandoramoon.readthedocs.io/)
- Hadden and Lithwick timing estimates are prior-sensitive, while Jontof-Hutter et al. give a 97.7th-percentile upper mass limit of 7.74 Earth masses. Taking the best-first-look moon mass and period at face value, a circular-orbit Kepler/Hill calculation gives prograde-reference separations 0.440 Hill radii at the 15.06 Earth-mass fit and 0.442–0.447 at 7.74–2.7 Earth masses. Physical moon semimajor axis drops from about 577,000 km to 464,000–330,000 km and maximum barycentric timing scale grows from 1.9 to 3.0–5.9 min, before projection. These calculations are illustrative, since both moon mass and orbit could change in a refit and the allowed stability interval depends on eccentricities and the orientation. [Hadden and Lithwick](https://arxiv.org/abs/1611.03516), [Jontof-Hutter et al. Table 4](https://doi.org/10.3847/1538-3881/abd93f), [saved first-look parameters](../../results_kepler2_rerun/search/KOI-2092.03/summary.json)

- In a paired single-seed follow-up of the full quarter-depth fit (same seed 421 and recall 0.95), the standard host-mass range 6.16–18.47 Earth masses returned ln B = 6.06 ± 0.73. Replacing it by a literature-motivated 1–7.74 Earth masses and reducing the absolute moon mass ceiling from 6.16 to 3.87 Earth masses returned ln B = 3.34 ± 0.71. Both point runs pass Pandora’s jackknife. Both planet-only models trigger Pandora’s (a/R_\star) edge warning (11% of the posterior at the prior’s upper end), so this experiment is a sensitivity check of a fragility, not a replacement for the archived five-seed vote. The restricted point fit yields a 4.89-Earth-mass planet and a 3.54-Earth-mass companion (mass ratio 0.72), 1.52 Earth radii and 11.37 days. The absolute moon cap does not enforce a mass-ratio cap on every paired draw. [Driver](mass_prior.py), [complete results](mass_prior.json)

### Inferences

- A lower independently plausible planet mass does not exclude this lunar period by Hill scaling alone, because the period ratio almost fixes the normalized separation. It changes the projected orbit size and timing signal and needs refitting.
- The moons preferred by the independent halves are very different in density from the full-model first look. Treat the median moon radius, separation, effective planetary size and inclination as hypothesis fit parameters of a fragile light-curve model.

### Gaps

- The prior experiment above is a controlled sensitivity check, not a fully calibrated joint dynamics model for all planets. No moon posterior or occurrence upper limit is derived.
