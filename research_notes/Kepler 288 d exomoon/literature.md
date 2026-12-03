# Published evidence for Kepler-288 d

## What is established about the system?

### Takeaway

Kepler-288 d is the 56.64-day, roughly 2.6–3.7 Earth-radius outer planet of three known transiting planets. The period is well established. The transit geometry and physical radius are fit-dependent, and the quoted catalog masses are estimates from the mass–radius relation.

### Cited Findings

- The host is KIC 4455231, also TIC 121785939. The three planets b, c and d are K01332.02, .01 and .03, respectively. Their periods are about 6.0975, 19.3058 and 56.6379 days in DR25. The star is faint (Kp 15.151, TESS magnitude 14.6516) and about 1.19 kpc away. The DR25 record for d has four zero false-positive flags, each of which addresses the planet's Kepler transit. [NASA Exoplanet Archive system overview](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-288) [SIMBAD cross-identifications](https://simbad.u-strasbg.fr/simbad/sim-basic?Ident=Kepler-288&submit=SIMBAD+search)
- The three planets have 2014 statistical validations based on the reliability of Kepler multiplanet systems. Rowe et al.'s Table 3 gives d a 56.633742 ± 0.000908 day period, 2.67 ± 1.27 Earth radii, impact parameter near 0.41, 589 ppm depth and 6.039 h duration. [Rowe et al. validation](https://arxiv.org/abs/1402.6534) [Table 3](https://www.nasa.gov/wp-content/uploads/2015/04/arxivvalidationmultisiii.pdf#page=100)
- In the Archive's published-solution table, the DR25 planet d solution gives 56.637918 ± 0.0007039 days, 3.68 +0.57/−0.85 Earth radii, b = 0.298 +0.184/−0.298, a/R⋆ = 68.6 ± 13.8, depth 589.7 ± 30.8 ppm, and a 6.172 ± 0.26 h duration. DR24 instead gives 3.62 Earth radii, b = 0.9585 +0.0089/−0.6679 and an 8.043 h duration. Berger et al. give 2.590 +0.168/−0.177 Earth radii, Morton et al. 3.53 +0.78/−0.88, and Fulton and Petigura 3.513 ± 0.448. Published a is about 0.273–0.293 au. Zero eccentricity is an entry from circular transit solutions, so estimates conditional on circularity should be labeled. [NASA Exoplanet Archive system overview](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-288)
- A direct TAP query of `pscomppars` on 2026-12-03 gave planet masses b/c/d = 3.43/8.50/7.61 M⊕, all with `pl_bmassprov = M-R relationship` and mass reference `Calculated Value`. In that same query, the 1.091 R☉ and 2.67 R⊕ for d reference Rowe 2014, and 0.842 M☉ references Fulton and Petigura 2018. The DR25 stellar inputs used by the local Kepler search give 1.522 R☉ and 1.04 M☉, plus a separate radius-derived 13.116 M⊕ for d. The public NASA Science planet description lists 7.61 M⊕ without the calculation provenance. [NASA TAP interface](https://exoplanetarchive.ipac.caltech.edu/docs/TAP/usingTAP.html) [Archive calculation methods](https://exoplanetarchive.ipac.caltech.edu/docs/pscp_calc.html) [NASA Science catalog entry](https://science.nasa.gov/exoplanet-catalog/kepler-288-d/)

### Inferences

- A model that compares radius, mass and Hill scales should explicitly state which solution underlies the conversion, since mixing composite and DR25 physical radii or masses can produce misleading precision.
- The difference between DR24 and DR25 morphology provides an empirical reason to test transit shape sensitivity when ingress/egress residuals drive a moon statistic.

### Gaps

- I found no primary source for a direct RV or dynamical planet-mass measurement of d and no publication claiming a moon around Kepler-288 d. This statement concerns the sources checked and scopes the local ln B result.

## What does published transit timing establish?

### Takeaway

Holczer et al. measured excess timing scatter for d, while their periodogram and catalogs gave no significant periodic TTV for d. Their photometry is another analysis of the same Kepler mission data.

### Cited Findings

- Holczer Table 2 for d gives 19 measurements, period 56.63849917 ± 0.00001971 d, reference time BJD 2455195.058422 ± 0.019061, median single-transit S/N 5.5, 6.0469 h duration and 657 ppm depth. The `V` column indicating significant TTV is blank. Table 4 gives robust O−C scatter 46.30 min versus median formal error 19.29 min. The scatter statistic has log10(p) = −3.4 (about 4×10⁻⁴), while the strongest periodogram peak at 550.50 d has log10(p) = −0.3 (about 0.50). This separates excess scatter from evidence for periodicity. The target is absent from Tables 5/6 (significant long-term TTV/periodic fit). Planet c lacks the V flag too and has robust scatter 15.07 min versus 17.77 min errors. [Holczer et al. paper and selection methods](https://arxiv.org/abs/1606.01744) [Target-filtered machine-readable tables](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F225%2F9&KOI=1332.01..1332.03&-out.max=200)
- For d, Holczer Table 3 has epochs 0, 1, 3–12, and 15–21, referenced to the Table 2 ephemeris. O−C is −52 to +67 min, with per-epoch uncertainties of 10–40 min at the reported precision. Epoch 4 carries outlier code 1, meaning its individual transit did not pass the authors' F-test against constant flux. Epochs 6 and 21 carry the flag for another planet's transit in the broader detrending window. The corresponding c transit centers are about 12.05 h and 15.06 h before d, beyond the two transits' combined half-duration of about 5.21 h and inside the authors' 16.46 h threshold. The authors fit only timing in targets with median single-transit S/N below 10, holding duration and depth fixed. All d duration/depth variation entries are blank or sentinel values. [Holczer et al. section 2.4](https://arxiv.org/pdf/1606.01744#page=9) [Target-filtered epoch-level table](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F225%2F9%2Ftable3&KOI=1332.03&-out.max=unlimited)
- Ofir et al.'s spectral approach Table 1 query returns no row for any of the three Kepler-288 KOIs. This checks the published detection catalog and does not by itself establish which target curves met inclusion criteria. [Ofir et al.](https://doi.org/10.3847/1538-4365/aa9f2b) [Target-filtered results table](https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J%2FApJS%2F234%2F9&KOI=1332.01..1332.03&-out.max=200)
- Schmitt et al. included Kepler-288 in a search for additional planets, with three fitted confirmed planets and zero known additional candidates in the selection table. The search targeted additional planetary transits. [Schmitt et al. target sample](https://iopscience.iop.org/article/10.3847/1538-3881/aa62ad/pdf#page=11)

### Inferences

- With the DR25 periods, P_c/P_b = 3.166200 and P_d/P_c = 2.933723. The c–d 3:1 second-order term has a frequency corresponding to 854.6 d, computed as 1/|3/P_d−1/P_c|. Proximity to 3:1 neither establishes a resonance nor determines the timing amplitude. At d's transit sampling, the fundamental c–d synodic period (29.29 d) can alias to the same 854.6 d. The b–d synodic fundamental (6.833 d) can alias to 196.1 d, or 3.46 d transits. The latter is a frequency calculation rather than a prediction that planet b's amplitude is measurable. Known planets can contribute timing structure and their direct transit overlap is explicitly flagged at two d epochs. [Deck & Agol on second-order resonances](https://arxiv.org/abs/1509.08460) [Deck & Agol on synodic chopping](https://arxiv.org/abs/1411.0004)
- An aliased period of 2–4 transit epochs can guide screening. It does not identify a moon, because conjunction chopping and spot-induced disturbances can produce short apparent periods. [Kipping, The Exomoon Corridor](https://arxiv.org/abs/2012.00764)

### Gaps

- These checks do not assign the excess scatter to dynamical TTV, photometric variability, imperfect shape or timing errors, nor do they measure a periodic timing amplitude. Published epoch uncertainties are coarse enough that reanalysis should use the original flux and timestamps for inference.

## What are the physical and instrumental checks?

### Takeaway

There is geometric room for compact stable satellite orbits under reasonable assumptions. The high fitted mass and low fitted radius are the more consequential physical issue for the particular pipeline solution.

### Cited Findings

- Domingos et al. give critical circular-orbit semimajor axes of 0.4895 Hill radii for prograde and 0.9309 for retrograde test-particle satellites, with eccentricity shrinking the stability domain in their simulations. Applying these restricted three-body scales to a high satellite-to-planet mass ratio or testing survival under tides and secular changes requires additional dynamical modeling. [Domingos, Winter & Yokoyama](https://doi.org/10.1111/j.1365-2966.2006.11104.x)
- In the simple circular coplanar limit the moon's projected reflex displacement causes TTV and the corresponding velocity causes TDV, with approximate quarter-cycle phase offset. The mass–separation degeneracy and undersampling mean that TTV alone does not determine the true satellite period or mass. Transit chord and inclination effects complicate the velocity-only TDV relation. [Kipping, Transit timing effects due to an exomoon](https://academic.oup.com/mnras/article/392/1/181/1071655)
- The 29.43-minute Kepler integrations smear contact structure. A cadence-integrated transit model addresses that smearing. Incomplete/variable sampling and rotating spots can still bias measured timings. [Kipping on finite integrations](https://arxiv.org/abs/1004.3741) [Mazeh et al. on cadence and stellar activity](https://doi.org/10.1088/0067-0049/208/2/16)
- As case studies on other targets, independent teams have obtained materially different moon inferences after changing reduction, limb-darkening, or photodynamical assumptions. Their disagreements illustrate model sensitivity and their rates are specific to their own targets and tests. [Heller & Hippke reanalysis](https://arxiv.org/abs/2312.03786) [Kipping et al. response](https://www.nature.com/articles/s41550-025-02547-1)

### Inferences

- A circular orbit with 13.116 M⊕, 1.04 M☉ and 0.2926 au gives a planet-only Hill radius of about 1.02 million km, including 0.50 million km out to the nominal 0.4895 prograde limit, and a maximum prograde period of about 11.2 d in the test-particle approximation. A circular conversion with the 7.61 M⊕ estimate gives roughly 0.9 million km. The projected temporal shift depends on the fitted transit velocity, so the distance scale and the repository's shorter time-domain cut are compatible. [Domingos et al.](https://doi.org/10.1111/j.1365-2966.2006.11104.x) [NASA Exoplanet Archive](https://exoplanetarchive.ipac.caltech.edu/overview/Kepler-288)
- Combining the repository's marginal medians q = 0.435, Rm/R⋆ = 0.003708 with the screen's fitted-radius-derived 13.468 M⊕ and adopted stellar radius of 1.522 R☉ illustrates a satellite of about 5.86 M⊕, 0.616 R⊕, approximately 138 g cm⁻³ and 14 ppm geometric transit depth. These are combinations of separate marginal summaries, with no claim about an actual joint posterior draw or credible interval. A 5.9 M⊕ pure-iron model gives about 1.25 R⊕ using the published 0.815 M^(1/4.176) relation. The median fit therefore has a mass/radius mismatch even against dense ordinary material. [Pure-iron curve](https://doi.org/10.3847/1538-4357/ab7379) [Solid composition comparison](https://doi.org/10.1088/0004-637X/787/2/173)
- At 56.63765 days, the circular transit fit's a/R⋆ of 68.17 implies a stellar density of 1.87 g cm⁻³. The adopted DR25 physical host parameters 1.04 M☉ and 1.522 R☉ instead imply about 0.415 g cm⁻³. The ratio ≈4.49 corresponds to a transit-speed ratio of 1.65. If attributed entirely to eccentricity and evaluated at the most favorable orientation, this would require e ≥ 0.46. Uncertain stellar parameters, transit geometry and smearing prevent treating that figure as an eccentricity measurement. [Dawson & Johnson on the photoeccentric effect](https://arxiv.org/abs/1203.5537) [Price et al. on low-S/N limits](https://arxiv.org/abs/1412.0014)

### Gaps

- Constraining the fraction of joint draws with a physically allowed satellite mass–radius pair requires the joint posterior and a refit or careful reweighting. The marginal medians alone cannot demonstrate posterior-wide exclusion.
