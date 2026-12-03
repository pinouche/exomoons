# Architecture, formation, and atmosphere

## What makes Kepler-167 e a Jupiter analog?

### Takeaway

Kepler-167 e matches Jupiter in mass and is a cool gas giant on a low-eccentricity orbit, with a much shorter year around a dimmer star. The compact inner planetary system and inferred heavy-element enrichment distinguish it from the Solar System.

### Cited Findings

- Chachan et al. measure (1.01^{+0.16}_{-0.15}) Jupiter masses, (10.16\pm0.42) Earth radii (0.91 nominal Jupiter radii), (1.883\pm0.027) AU, (1.68^{+0.34}_{-0.33}) g/cm³, and (134.4\pm4.0) K assuming Bond albedo 0.30 and perfect redistribution. Jupiter orbits at 5.203 AU and takes about 11.86 years, with eccentricity 0.0487. The original paper estimated Kepler-167 e's eccentricity as (0.06^{+0.10}_{-0.04}), with the 2022 paper reporting the broader 3σ bound (e<0.29). [Chachan et al. 2022, Tables 2–3](https://arxiv.org/html/2112.00747) [Kipping et al. 2016](https://arxiv.org/abs/1603.00042) [NASA Jupiter Fact Sheet](https://nssdc.gsfc.nasa.gov/planetary/factsheet/jupiterfact.html)
- All four known planets transit. Periods of b, c, d are 4.393, 7.406 and 21.804 days, respective radii 1.718, 1.674 and 1.238 Earth radii, and respective semimajor axes 0.0483, 0.0684 and 0.1404 AU. Their masses are missing in the 2022 observational fit; the paper also offers a population mass-radius estimate of (15.7^{+11.6}_{-6.5}) Earth masses in total, based on their radii, with corresponding predicted RV semi-amplitudes below the authors' noise floor. The archivable transit configuration indicates near edge-on sky inclinations, with unknown nodal longitudes. [Chachan et al. 2022, Table 3 and §IV.2](https://arxiv.org/html/2112.00747)
- Discovery paper modeled an evolving water snow line and illustrates approximately 1.39 AU at 2 Myr, inside the planet's present 1.9-AU orbit. The snow line is a temperature boundary in the original disk, distinct from equilibrium temperature and subject to disk evolution. Kipping et al. noted that an undetected planet could inhabit the gap. [Kipping et al. 2016, Figures 8–9 and §6.2](https://escholarship.org/content/qt9nf0s11g/qt9nf0s11g.pdf)
- Early surveys found a positive association between inner super-Earths and outer cold giants in certain samples. Ruggieri et al. (2026) use 137 known cold-Jupiter hosts in an RV sample and report consistency with no strong general correlation at average stellar metallicity and mass; its mass/period cuts differ from prior studies. Kepler-167 itself establishes that the two populations can coexist. [Zhu and Wu 2018](https://arxiv.org/abs/1805.02660) [Ruggieri et al. 2026](https://doi.org/10.1051/0004-6361/202557734)

### Inferences

- From (L_\star=0.289 L_\odot) and (a=1.883) AU, the characteristic stellar irradiation is (0.0815) times Earth's, versus (0.0369) for Jupiter. Kepler-167 e receives ~2.21 times Jupiter's irradiation but stays cold. Its year is ~25% Jupiter's and semimajor axis ~36% Jupiter's, while the radius comparison uses the conventional equatorial Jupiter unit. [Chachan et al. 2022](https://arxiv.org/html/2112.00747) [NASA Jupiter Fact Sheet](https://nssdc.gsfc.nasa.gov/planetary/factsheet/jupiterfact.html)
- The separation in semimajor axis between d and e is a factor 13.4, and the period ratio is 49.1. The gap is a gap in the known planets. Simultaneous transits and low eccentricity are consistent with a dynamically quiet system, with caveats from nodal and eccentricity uncertainties. [Chachan et al. 2022](https://arxiv.org/html/2112.00747) [Kipping et al. 2016](https://escholarship.org/content/qt9nf0s11g/qt9nf0s11g.pdf)

### Gaps

- The search did not surface a later secure dynamical mass for b, c or d, evidence of an additional planet, or a measurement of mutual nodal angles. The present orbital distance and schematic snow line leave the birthplace and migration path undetermined.

## What does the system tell us about formation?

### Takeaway

The measured mass and small radius favor substantial heavy-element enrichment in a standard cooling model. A separate forward model then uses that enrichment and the inner planets to argue for a large, solid-rich primordial disk.

### Cited Findings

- Chachan et al. §IV.1 and Figure 4 estimate bulk heavy-element fraction (Z_p=0.21\pm0.05), or (66^{+20}_{-18}) Earth masses in elements heavier than helium. The calculation uses the observed mass and modeled age as priors and the transit-derived radius as the independent datum in giant-planet cooling/structure models, with an updated hydrogen-helium equation of state. Host ([\mathrm{Fe/H}]=+0.02\pm0.07) dex implies (Z_\star=0.015\pm0.003) with the adopted solar composition. Jupiter's inferred enrichment varies by interior model, with sample Juno-based estimates ~11–30 Earth masses. [Chachan et al. 2022](https://arxiv.org/html/2112.00747) [Mission Juno summary of the Juno-derived estimates](https://www.missionjuno.swri.edu/news/jupiter-turns-out-to-be-inhomogeneous) [Wahl et al. 2017, Juno-based models](https://doi.org/10.1002/2017GL073160)
- The disk analysis (§V.1–V.2) uses the Birnstiel two-population dust growth, drift and fragmentation prescription, adapted in the twopoppy code. The small-grain population stays fixed in size and large grains change with radius and time. A viscous gas disk and adopted irradiation profile set the conditions for the pebble flux and core growth. Fixed illustrative parameters include turbulence (\alpha=10^{-3}) and fragmentation velocity 10 m/s. The broader grid samples disk sizes, masses, dust-to-gas ratios and seed insertion times, with (0.01\,M_\oplus) seeds and core endpoints of 10, 15 and 20 Earth masses. The seeds' orbital locations in the simulation are fixed at 3.2, 5.6 and 8.2 AU for those endpoints. These are imposed locations dictated by the adopted isolation-mass formula and disk profile. [Chachan et al. 2022 §V.1–V.2](https://arxiv.org/html/2112.00747) [Birnstiel et al. 2012](https://doi.org/10.1051/0004-6361/201118136) [Kepler-167 branch of the dust evolution code](https://github.com/y-chachan/two-pop-py/tree/kepler-167)
- In the model, many pebbles drift past the core while it grows, feeding the inner system. Once the core reaches pebble isolation mass, the resulting pressure bump suppresses new inward drift. To infer *Kepler-167's* initial disk parameters, §V.3.3/Figure 9 define a narrower grid with seed time (10^5) years, fixed initial dust-to-gas mass ratio 0.015, and chosen 15–20 Earth-mass isolation cores. Three criteria are: reach the isolation mass by 1 Myr to leave time for gas accretion, send at least 130 Earth masses of solids inward, and retain at least (66-M_\mathrm{iso}) Earth masses of solids beyond the core when it isolates. The inner-disk requirement was already exceeded by models that met the first and third criteria, with ≥165 Earth masses supplied. The remaining outer solid supply is the main driver of the inferred mass/radius boundary, since solids drain out more quickly from smaller disks. Viable models span initial solid masses ≳300 Earth masses and characteristic disk radii ≳40 AU. Late solid accretion provides a plausible enrichment source and is handled as a reservoir requirement rather than explicitly simulated. [Chachan et al. 2022 §V.3.3 and Figure 9](https://arxiv.org/html/2112.00747)
- Figure 10 overlays the same model boundary on independently measured dust continuum data from Tobin et al.'s ALMA/VLA Class 0/I Orion protostar survey. The systems are comparison objects and do not include Kepler-167's own primordial disk. Chachan's thesis reproduces the same methods and figures. Coleman and Nelson ran an independent 2016 formation study that produced qualitatively similar architectures using radial structure in gas disks and late giant formation, showing Kepler-167 as a comparison in Figure 10. That predates the 2022 mass and abundance inference and does not recover the quantitative 300 Earth mass/40 AU boundary. [Tobin et al. 2020](https://arxiv.org/abs/2001.04468) [Chachan et al. 2022 §V.3.3 and Figure 10](https://arxiv.org/html/2112.00747) [Chachan thesis](https://thesis.library.caltech.edu/14509/1/Chachan_Yayaati_2022.pdf#page=54) [Coleman and Nelson 2016](https://doi.org/10.1093/mnras/stw1177)

### Inferences

- (Z_p/Z_\star\approx14) compares bulk heavy-element fractions. The 66 Earth-mass estimate integrates heavy elements over the whole planet, potentially including material mixed through an H/He envelope. Neither a core mass nor an atmospheric metallicity follows directly. The inferred enrichment is high relative to Solar System Jupiter, while Chachan et al. describe it as typical for an extrasolar planet of this mass.
- The quantitative disk limits are conditional on the formation model. The same study shows a poorer chance of growth for late seeds and a tradeoff between disk size and the required amount of solids. Its fixed seed positions do not measure where the giant formed or how far it migrated; comparison to the present orbit suggests possible migration only under the model assumptions.

### Gaps

- No independent paper surfaced that redetermines Kepler-167's 300 Earth-mass and 40 AU constraints. Newer orbital/photometric work offers fresh measurements in other domains, and the Orion survey independently supports the plausibility of similar disks, not a reconstruction of this particular disk.

## What have observations established about the atmosphere and rotation?

### Takeaway

The atmosphere has motivated several models and a withdrawn JWST spectroscopy proposal. A separate, executed JWST program constrained the planet's projected shape and yields a conditional lower bound on its rotation period.

### Cited Findings

- Spitzer measured a partial transit in a photometric band; the CH₄ structure, deep H₂O cold trap, possible NH₃ condensation, and 3.4 μm photochemical hydrocarbons were predictions or Saturn analogies. The simple 1-MJ, 130-K model has about 50 ppm contrast between 1–2 μm methane features and a deep 5-μm window. The paper's low-mass 0.3-MJ case gave ~200 ppm and its Saturn-scaled model also assumes a Saturn mass, both far below the later RV mass. Cloud decks, refraction and missing condensation/diffusion treatments could alter the predicted spectra. [Dalba and Tamburo 2019, Figure 4 and §4](https://doi.org/10.3847/2041-8213/ab0bb4)
- High gravity, little atmospheric scale height in a cold atmosphere, a faint star, potential haze and sparseness of repeat transits impede atmosphere work. Proposal GO 5531 (Changeat) targeted dedicated NIRISS/SOSS atmospheric spectroscopy, and STScI's transiting-exoplanet list records it as withdrawn. The different GO 6491 (Cassese) collected ≈59.78 hours of NIRSpec/PRISM spectra over 0.6–5.3 μm in October 2024, published as wavelength-integrated transit analyses for oblateness and exomoons. [Chachan et al. 2022 §VI](https://arxiv.org/html/2112.00747) [STScI proposal 5531](https://www.stsci.edu/jwst-program-info/download/jwst/pdf/5531/) [STScI TrExoLiSTS](https://www.stsci.edu/~nnikolov/TrExoLiSTS/JWST/trexolists.html) [Cassese et al. 2026, §III](https://arxiv.org/html/2511.02067) [Kipping et al. 2026](https://doi.org/10.3847/1538-3881/ae743d)
- The latest Cassese et al. version compares spherical and oblate fits and detects no preference. The conservative 95% upper limit on *projected* flattening is (f<0.097), with pipeline/model choices as tight as 0.065. The conservative limit permits Jupiter-like flattening and translates to a rotation period ≥7.11 hours if the spin axis lies in the sky plane and Jupiter-like internal parameters are adopted. Exposure-long trends and ingress/egress-scale correlated noise weaken shape constraints. [Cassese et al. 2026 §V–VI](https://arxiv.org/html/2511.02067) [Journal version](https://doi.org/10.3847/1538-3881/ae3a81)

### Inferences

- At (T=134.4) K, using (g=GM/R^2\approx30.5) m/s² and an assumed H/He mean molecular weight of 2.3 atomic mass units gives an illustrative scale height (H\approx16) km. One atmospheric scale height changes the transit depth by (2R_p H/R_\star^2\approx7.6) ppm, using the fitted stellar radius 0.749 solar radii. Multi-scale-height features of tens of ppm are plausible within these assumptions. [Inputs from Chachan et al. 2022, Tables 2–3](https://arxiv.org/html/2112.00747)

### Gaps

- No published molecular detection or atmospheric retrieval for Kepler-167 e surfaced in targeted searches through 1 December 2026. A true spin period, orientation, or detailed internal structure is also unknown.
