# Kepler-359 d planetary system and published observations

## Which planet and which radius apply?

### Takeaway

Kepler-359 d is a validated planet with a roughly 77.09-day orbit. Published light-curve fits place its radius near four Earth radii with material uncertainty. The local size cut used a 29.77-Earth-radius DR25 fit from a very different transit geometry.

### Cited Findings

- Kepler-359 is KOI-2092, KIC 6696580 and TIC 275568400. It has three statistically validated transiting planets from the 2014 Rowe et al. analysis. The Archive discovery rows list b (KOI-2092.02), c (KOI-2092.01) and d (KOI-2092.03) at approximately 25.56, 57.69 and 77.10 days and 3.53, 4.30 and 4.01 Earth radii. The host has Kepler magnitude 15.886 and an Archive distance of about 1.44 kpc. The stellar parameters used by the local search are from the KOI row, 1.049 solar radii, 1.107 solar masses and 6228 K. The overview banner instead selects 0.98 solar radii and 5999 K, so label the chosen values by source. [NASA Exoplanet Archive, architecture and stellar parameter tables](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-359) · [Rowe et al. 2014, ApJ 784:45](https://doi.org/10.1088/0004-637X/784/1/45) · [SIMBAD identifiers](https://simbad.harvard.edu/simbad/sim-id?Ident=Kepler-359) · [Repository KOI input](../../results_kepler2_rerun/planets.csv)
- **Discovery solution:** Rowe et al. give a 77.095691 ± 0.001453 day period, epoch BJD 2455035.67392 ± 0.01213, 4.01 ± 1.91 Earth radii, impact parameter near 0.92 and duration 3.476 ± 0.233 hours. The NASA public planet page gives a reference semimajor axis of 0.372 au. [Rowe et al. 2014, planet table](https://www.nasa.gov/wp-content/uploads/2015/04/arxivvalidationmultisiii.pdf#page=118) · [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-359) · [NASA planet profile](https://science.nasa.gov/exoplanet-catalog/kepler-359-d/)
- **DR25 KOI solution:** The 29.77 (+8.88/−3.80) Earth radii come from the regular Q1–Q17 DR25 KOI table, not the supplemental table, in which the radius field is empty. Nominal impact parameter is 1.227 (+69.9/−2.409) and nominal planet-to-star radius ratio 0.259869 (+69.88764/−2.400128), as listed by the Archive. Those formally extreme errors and the shallow fitted depth of 942.8 ± 86.9 ppm are a reason to avoid treating 29.77 as a secure physical radius. Earlier DR24/Q1–Q16/Q1–Q12 KOI solutions give 30.34 (+13.03/−2.76) Earth radii with similar grazing geometry. Morton et al. and Fulton & Petigura report large or very uncertain derived values based on the DR24 size ratio, according to the Archive provenance. [NASA Exoplanet Archive, d planetary solutions, Archive Notes, and candidate provenance](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-359)
- **Independent light-curve determination:** Jontof-Hutter et al. (2021) use their own transit fit for d and report 3.68 (+0.24/−1.17) Earth radii with P = 77.085 days and equilibrium temperature 390 ± 16 K under their own thermal assumptions. Hadden & Lithwick (2017) give 4.6 ± 0.9 Earth radii, using the radius ratio from Rowe et al., and P = 77.083 days in their dynamical fit. Holczer et al. report a linear ephemeris of 77.08747473 ± 0.00001828 days, BJD 2455189.912704 ± 0.017916 and 3.3692 hour duration, as indexed by the Archive. The periods differ by minutes according to data and ephemeris model. [Jontof-Hutter et al. 2021, AJ 161:246, §6 and Table 12](https://doi.org/10.3847/1538-3881/abd93f) · [Hadden & Lithwick 2017, AJ 154:5, Table 1 footnote f](https://iopscience.iop.org/article/10.3847/1538-3881/aa71ef/pdf#page=12) · [NASA Exoplanet Archive, Holczer et al. row](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-359)
- **Repository geometry and mass:** For KOI-2092.03 the transit fit gives P = 77.08706586 ± 0.00103174 days, radius ratio 0.030991 ± 0.004512, impact parameter 0.9385, total duration 3.4248 hours, fitted depth 764 ppm and nominal radius 3.546 Earth radii calculated with the adopted 1.049 solar-radius star. Multiplying the formal radius-ratio error at fixed stellar radius gives roughly 0.52 Earth radii and excludes stellar-radius and geometry uncertainty. The input KOI catalog row carries 317.83 Earth masses as a Chen–Kipping estimate based on 29.77 Earth radii. The actual moon search used 12.34 Earth masses, the mass–radius estimate recomputed from its fitted radius. Neither is a measured dynamical mass. [Project saved fit](../../results_kepler2_rerun/search/KOI-2092.03/summary.json) · [Repository catalog](../../results_kepler2_rerun/planets.csv) · [Mass-prior code](../../src/exomoons/search.py#L200)

### Inferences

- Treat the planet as near the 4-Earth-radius cutoff, with lower central values in the local and Jontof-Hutter direct fits. The disagreement with the DR25 KOI row is consistent with the grazing-transit geometry degeneracy. At b > 1, only partial overlap can occur and size alone does not determine the depth. The sharply different fitted impact parameters and radius ratios identify a geometry-model difference. [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-359) · [Jontof-Hutter et al. 2021, Table 12](https://doi.org/10.3847/1538-3881/abd93f) · [Local transit fit](../../results_kepler2_rerun/search/KOI-2092.03/summary.json)
- The small uncertainty quoted for the Holczer linear period cannot substitute for predictive uncertainty on an individual future transit in a system with measured timing variations. [NASA Exoplanet Archive, d ephemerides](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-359) · [Jontof-Hutter et al. 2021, §§5.1 and 6](https://doi.org/10.3847/1538-3881/abd93f)

### Gaps

- No basis to resolve the cutoff to a hard true radius using the point estimates alone. The local fit does not publish a joint grazing-geometry and stellar-property radius posterior.

## How strong is the moon-free timing explanation?

### Takeaway

Kepler-359 c and d lie close to the 4:3 period ratio, and the published TTV measurements and planet-only dynamical models supply an explicit alternative to a moon-induced wobble. Planet d’s mass remains weak and prior-sensitive.

### Cited Findings

- Hadden & Lithwick place c and d close to 4:3, with weakly constrained masses informed by the short-period conjunction-driven TTV component called chopping. They stress that Kepler measured only a small fraction of the fundamental TTV super-period and that the fitted periods covary with its amplitude. Their default TTV mass for d is 2.7 (+2.5/−1.5) Earth masses, with 4.4 (+2.4/−1.3) under a higher-mass prior. The value 2.7 in NASA’s public profile is this TTV inference, presented there without an interval. [Hadden & Lithwick 2017, Table 1 and Appendix A, Fig. 24](https://iopscience.iop.org/article/10.3847/1538-3881/aa71ef/pdf#page=18) · [NASA planet profile](https://science.nasa.gov/exoplanet-catalog/kepler-359-d/)
- Jontof-Hutter et al. report upper bounds of 7.74 Earth masses for d and 9.90 for c in their coplanar forward TTV analysis. Their figures summarize upper limits at the 97.7th percentile. They identify c as a timing follow-up target with a super-period much longer than the Kepler observing baseline and identify a weak mass limit for d. The paper's Table 4 reports a modeled future d transit-time spread longer than one day at each forecast epoch in that table. It is an estimate based on their orbital posteriors, not a measured TTV amplitude. [Jontof-Hutter et al. 2021, §§5.1 and 6, Tables 4 and 12 and Fig. 5](https://doi.org/10.3847/1538-3881/abd93f)
- Ofir et al. used a different Kepler light-curve method and reported significant low-frequency timing variations for all three planets of KOI-2092, discussing near-resonance or resonance as a possible cause. Gajdoš et al. reported a roughly 1,270 ± 130 day period and amplitude 23 ± 6 minutes for c in a sinusoidal timing fit. That fitted modulation is not the same quantity as the formal c–d 4:3 beat period calculated from fitted orbital periods. [Ofir et al. 2018, ApJS 234:9, system 30 and Fig. 40](https://iopscience.iop.org/article/10.3847/1538-4365/aa9f2b/pdf#page=20) · [Gajdoš et al. 2019, RAA 19:41](https://doi.org/10.1088/1674-4527/19/3/41)

### Inferences

- The standard kinematic 4:3 beat estimate is \(1/|4/P_d-3/P_c|\). Using Hadden & Lithwick’s table periods 57.693 and 77.083 days gives 9,323 days or 25.5 years. Jontof-Hutter Table 12 periods (57.711 and 77.085 days) give 10,824 days or 29.6 years. These are formal estimates sensitive to small changes in fitted periods. They are distinct from the roughly four-year dataset span and do not establish libration or prove that one simple sinusoid describes the timing. [Hadden & Lithwick 2017, Table 1 and Appendix A](https://iopscience.iop.org/article/10.3847/1538-3881/aa71ef/pdf#page=18) · [Jontof-Hutter et al. 2021, Table 12 and §5.1](https://doi.org/10.3847/1538-3881/abd93f)
- An independent search that restricts the planet-only comparison to a linear ephemeris can give a moon model credit for absorbing actual planet–planet TTVs. A fair repetition test should preserve the d transit shape/depth treatment in both models and include planet–planet timing in the planet-only null. The timing literature does not explain a genuine leading/trailing dip directly. [Hadden & Lithwick 2017](https://doi.org/10.3847/1538-3881/aa71ef) · [Ofir et al. 2018](https://doi.org/10.3847/1538-4365/aa9f2b)

### Gaps

- No robust independently measured RV mass or precise eccentricity established by the sources I verified. Published TTV analyses provide model-dependent estimates and limits.

## Has a moon or other circumplanetary material been reported?

### Takeaway

Published references found for this target include interior models and speculative ring/spin dynamics. I found no primary publication reporting an exomoon detection or proposing an observed exomoon candidate around Kepler-359 d.

### Cited Findings

- Marston, Becker & Howe (2026) include c and d in their modeled population of low-density planets. Their table uses Hadden & Lithwick’s radius and mass for d, nominal density 0.15 (+0.17/−0.12) g/cm³, and gives a conventional hydrostatic model for d. The paper identifies six other targets as inconsistent with its core-accretion expectations. Their d envelope-fraction and core-mass values are model outputs using those input estimates, not direct observations. [Marston et al. 2026, ApJ 1005:204, Table 1](https://iopscience.iop.org/article/10.3847/1538-4357/ae78d1/pdf#page=4)
- Lu et al. (2025) found frequency matches consistent with a possible spin–orbit equilibrium for Kepler-359 d in a comparative simulation of other low-density systems, using Neptune-like oblateness and a range of assumed spin periods. The main ring hypothesis in that paper concerns HIP-41378 f. The Kepler-359 result is theoretical plausibility for a dynamical configuration and supplies no direct ring or moon evidence. [Lu et al. 2025, ApJ 980:39, §6 and Fig. 8, author preprint](https://arxiv.org/html/2410.00641v1#S6)

### Inferences

- The nominal low-density description depends on the selected size and prior-sensitive timing mass. It is an environment for hypothesis testing, not evidence in favor of a specific signal in a Kepler transit. [Hadden & Lithwick 2017](https://doi.org/10.3847/1538-3881/aa71ef) · [Jontof-Hutter et al. 2021](https://doi.org/10.3847/1538-3881/abd93f)

### Gaps

- A targeted search under Kepler-359, Kepler-359 d, KOI-2092, KOI-2092.03 and KIC 6696580 returned no primary announcement of a detected moon around this planet. This is a literature search result, not an exhaustive statement that no survey ever evaluated the system.
