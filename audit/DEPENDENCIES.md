# Installed dependencies and independent checks

Version numbers are exact matches between uv.lock and importlib.metadata in the workspace Python 3.12 environment. The implementation is the local installation, not an assumed upstream branch. Paths below are relative to .venv/lib/python3.12/site-packages unless marked as repository sources.

|Library|Inspected implementation and relevance|
|---|---|
|pandoramoon 2.1|search.py:50–121,220–336,371–515, sampling.py:265–320,457–548, nss.py:350–386,523–596, kernel.py:157–227, grids.py:43–96, ellipse.py:8–35, eclipse.py:75–203, gp.py:87–99,260–282. Findings D01–D09.|
|batman-package 2.5.3|batman/transitmodel.py:163–169,471,587–590. Exposure grid, native separation call and averaging. Tested compiled quadratic model as a black box. [Issue tracker](https://github.com/lkreidberg/batman/issues) lists a source-distribution concern for 2.5.3. [Older release notes](https://lkreidberg.github.io/batman/docs/html/index.html) include secondary-eclipse changes, a different path.|
|wotan 2.1.1|flatten.py:262–298,307–336,431–451 inverts exclusion mask, sorts as necessary, removes invalid values, splits gaps, restores missing trends. slider.py:51–66,146–171,284–336 uses half-open windows and supports interpolation. The transit mask excludes flux from trend estimation but cannot recover curvature in the hole. [Paper](https://arxiv.org/abs/1906.00966), [issues](https://github.com/hippke/wotan/issues).|
|lightkurve 2.6.0|utils.py:165–177,254–260 defines quality defaults copied by lc.py:10–16. The project reads FITS directly. Do not attribute cleaning to Lightkurve.|
|astropy 8.0.3|io/fits/hdu/hdulist.py:43, fitsrec.py:1005–1048 handle FITS opening and column conversion, including dimensions. lc.py:66–111 treats TIME as an array, so the calling code owns time conventions.|
|astroquery 0.4.11|mast/observations.py:324–338,527–545 constructs filtered queries and treats tables/rows differently from ID arrays (FFI filtering before obsid extraction). No remote archive completeness test.|
|dynesty 3.2.0|No import identified in src or scripts. Pandora detect calls its own nss.run. Dynesty convergence behavior cannot validate this evidence. Spot check of dynesty/sampler.py:1122–1130,1284–1289,1331–1335 confirms its remaining-log-evidence stop belongs to a different implementation.|
|scipy 1.18.1|optimize/_lsq/least_squares.py:937–960 checks initial residual finiteness and constructs loss. Finite output alone is insufficient to establish convergence.|
|numpy 2.5.5|linalg/_linalg.py:375,2265–2283. transit.py uses a singleton last dimension for batched solves. pinv discards small singular values, so null directions may yield tiny formal errors. Check rank before using timing errors.|
|numba 0.68.1|core/caching.py:763–794 caches compiled overloads. pandoramoon/_config.py:42–75 hashes its sources/config/tables and conditionally purges its own cache. This does not cover repository wrappers importing private kernels. Use fresh caches on version changes.|

## Interface and inference

D[0:9] holds likelihood inputs, D[9] is the moon switch, D[10] base vector, D[11:15] native transform indices/kinds/parameters, D[15:18] limb mode and auxiliaries, D[18:24] period/phase transform. White model length 24 verified. GP appends nine entries at 24, where the repository also begins extensions. gauntlet2.py:349–355 guards cap composition with GP/depth. Native zero-based order is u1,u2,Rstar,P,a/Rstar,k,b,w,e,t0,offset,Mplanet,rmoon,Pmoon,tau,Omega,i,e_m,w_m,Mmoon. Density indexing is correct here. Pin this interface and assert it before running. The q transform u1=2√q1 q2, u2=√q1(1−2q2) matches [Kipping](https://arxiv.org/abs/1308.0009). The phase path adds log Jacobian and period-prior weights, removed for best-fit lookup. D04 and D05 qualify the excluded tail. No exhaustive proof of transformed measure.

Default prior widths (settings.cfg:180–208) include a/Rstar 0.4–2.5 times Kepler prediction, planet radius 0.5–1.5 times nominal, b in [0,1], Rstar 0.8–1.2, planet mass 0.5–1.5. Thus moon bounds are relative to nominal values, allowing Mmoon/Mplanet up to 1 and radius ratio up to 1.4. The period cap 0.19P corresponds to a_m/R_H=[3(1+Mmoon/Mplanet)0.19²]^(1/3), about 0.477 in the test-particle limit and 0.60 at equal masses. This does not certify stability. Uniform inclination overweights poles versus isotropy. A node double cover is folded via half a cycle for circular moons. Eccentric variants require separate checks.

nss.run rejects the initial zero-likelihood plateau and estimates its complement by accepted fraction. Subsequent log-volume steps are −1/(N−j) and evidence uses logsumexp. The fast path does not apply the full sampler's cross-run stopping criteria. A prior-tail term sets a floor log(F) on log B, so the −15 retry cannot trigger for the D05 example even with complete moon-mode collapse. Linear averaging is appropriate for unbiased independent evidence estimates. See D02 for uncertainty. [Pandora 2.1](https://pypi.org/project/pandoramoon/2.1/) explicitly warns about fixed GP hyperparameters. [Pandora source](https://github.com/hippke/Pandora), [issues](https://github.com/hippke/Pandora/issues) and [upstream bug audit](https://raw.githubusercontent.com/hippke/Pandora/main/BUGS.md) were checked selectively. Historical dropped last exposure sample did not reproduce.

## Reproduction from repository root

```sh
tmp=$(mktemp -d)
export PYTHONDONTWRITEBYTECODE=1 NUMBA_CACHE_DIR="$tmp" MPLCONFIGDIR="$tmp" PANDORA_QUIET=1
.venv/bin/python -u audit/reproducers/deps_numeric.py
.venv/bin/python -u audit/reproducers/deps_signal.py
NUMBA_DISABLE_JIT=1 .venv/bin/python audit/reproducers/deps_cap.py
NUMBA_DISABLE_JIT=1 .venv/bin/python audit/reproducers/deps_gp.py
NUMBA_DISABLE_JIT=1 .venv/bin/python audit/reproducers/deps_lens.py
```

All five completed. The first two include compilation. deps_numeric compares fixed-geometry instantaneous models, endpoint versus high-resolution midpoint integration, and vertical integration of the overlap lens using I=1−u(1−μ)−v(1−μ)² divided by π(1−u/3−v/6). deps_lens independently sums pixels with JIT disabled. deps_gp computes an exact equal mixture over two kernel choices. deps_cap is algebra using installed prior fractions, not a sampler run. See D03–D08 for numbers.

## Reassessment of pandora_review/README.md

1. **Variability remains, partly mitigated.** deps_signal uses batman, 12 epochs, 20-day period, k=.1, b=.3, 120 s, 250 ppm independent noise, sinusoidal 1500 and 700 ppm trends (4.3 and 1.7 days), sampler seed 1. First-look log B for seeds 1–3 was −3.665, −0.651, −2.724 white, +4.718, +5.714, +7.699 active and −3.886, +1.204, −0.305 after exact trend division. The noise draws share the same star. No population inference. GP veto at vet.py:703–716,737–746 mitigates conditionally. Original GP recovery counts, alternate masks and narrower windows were not rerun.
2. **Mass-size independence persists.** 200,000 draws for nominal Jupiter mass, k=.1, solar radius gave 24.46% above 20 and 7.94% above 100 g/cm³. V2 cap is an additional screen, with D05. See [Kipping et al.](https://arxiv.org/abs/2201.04643) for a separate search.
3. **Mass jump bypassed.** Upstream 7.9 and 8.01 Earth radii give 47.99 and 317.83 Earth masses. search.py:202–214 supplies catalog or physics.py:15–32 continuous proxy. This proxy still lacks posterior scatter.
4. **Reach corrected on main calls.** True/default reach ratios 1.2593 and 1.4921 at 0.5 and 0.3 solar masses correspond to default deficits of 20.6% and 33.0% relative to true reach. The previous percentages used the other denominator. Actual window deficits also depend on margins. search.py:224–237,324 and multi_lc.py:205–206 override halfwidth. jwst.py:444–446 honors the override. Returned upstream reach metadata can still be solar.
5. **Contact only persists.** kernel.py:171–185 never applies a density-dependent Roche test. search.py:239–253 checks available room at host level, which cannot constrain each sampled orbit.

Other checks: resampling [0..9] by five returned [2,7]. Circular barycentre and node folding errors were below 4e−16 stellar radii. One 49-point SHO noise log likelihood agreed with a dense Gaussian solve to displayed precision, with NumPy slogdet floating-point warnings despite finite output. This does not validate step detection, hyperparameter inference or all GP implementations. D06 and D08 qualify prior claims on geometry and overlap. The earlier grazing and mask non-detections remain case studies. No independent rerun of the historical targets, exhaustive upstream issue history, native C source audit, GPU test, or cross-platform determinism test was made.

Independent check of D09 in edges.py intercepted the numerical sampler only, returning planet log Z=0 and moon log Z=−100. Installed detect issued zero extra calls with lower bound 0, two with lower bound 0.01 d. This validates the control-flow counterexample separately from the prior algebra.

For phase sampling in sampling.py:235–253,295–305,515–525, m has probability 1/[Q m(m+1)], δ uniform, Pm=Pp/(m+δ), and a uniform phase shift has unit Jacobian. The required weight is the period density times Pp Q m(m+1)/(m+δ)². The Pmax in the log weight cancels against the subsequent factor, consistent on retained support. This check does not rescue the discarded support. Compare the [Pandora model paper](https://arxiv.org/abs/2205.09410) to the specific installed release when interpreting a shortcut. Extreme a/Rstar below unity is outside the physical detached-transit domain. The local global-fit lower bound 1.2 reduces that risk but wider Pandora priors can reach below unity. No material effect was measured.
