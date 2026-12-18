# Reproducible experiments

Run at repository root in the audited .venv (Python 3.12). The checkout includes local data and ignored artifacts. A Git clone alone will lack inputs. Start in a clean shell without inherited EXOMOONS, E2E or FPR overrides. All scripts print diagnostics, including counterexamples to current behavior. A zero exit means the experiment ran. Preserve stdout for comparison. No production fits or archive downloads are required. The dependency experiment runs nine short synthetic first looks. A fresh Numba cache can take minutes.

~~~sh
tmp=$(mktemp -d)
export NUMBA_CACHE_DIR="$tmp" MPLCONFIGDIR="$tmp" PYTHONDONTWRITEBYTECODE=1
.venv/bin/python -m unittest discover -v
EXOMOONS_ROOT="$PWD" EXOMOONS_RUN=all2_rerun EXOMOONS_RULES="$PWD/results_corrected/rules_frozen.json" PYTHONPATH="$PWD/results_corrected/code/src:$PWD/results_corrected/code/scripts" .venv/bin/python results_corrected/code/scripts/c3_pytest.py
audit/reproducers/run_core.sh
.venv/bin/python audit/reproducers/physical.py
NUMBA_DISABLE_JIT=1 .venv/bin/python audit/reproducers/edges.py
.venv/bin/python audit/reproducers/support.py
audit/reproducers/verify.sh
.venv/bin/python audit/reproducers/legacy_archive.py
EXOMOONS_RUN=kepler2_rerun .venv/bin/python audit/reproducers/legacy_depth.py
.venv/bin/python audit/reproducers/inventory.py > "$tmp/inventory.tsv"
~~~

**Additional experiments and exact commands** are in [DEPENDENCIES](DEPENDENCIES.md) for all five deps scripts, [V2](V2.md) for both replay paths, and [LEGACY](LEGACY.md) for mission-specific counterexamples. The verify wrapper repeats the inexpensive dependency tests, E, timing, resume, C3 and both v2 replays. [Captured output](verification.txt) includes the complete cross-tabulation. It runs each mission in a separate process. The frozen test command bypasses run.sh to avoid appending to archived logs.

|ID|Design and outcome|Interpretation|
|---|---|---|
|C, [core.py](reproducers/core.py), [output](core.txt)|Seed 411. 100000 six-contrast Gaussian samples, fixed, fitted common mean or equicorrelated ρ=.5. Q tail at χ²₅ 99th percentile 1.946%, .951%, 6.011%. Top removal and selection shift mean rest z. 100 draws each of 160 constant epoch depths at SNR 2,3,5 yield 50,0,0 missing vetoes.|Tests working distributions, not mission prevalence. C01, C04.|
|C transit block|Circular planet b=.4, period 10d, k=.1. Noiseless timing error ≈0, white .025 min, spot −.56 min, outlier −.182 min, 1.1 stretch and .8 depth scale recovered, .02d offset recovered as 28.8 min. Independent high-resolution integrations in C11.|Exercises single-epoch fit rather than full evidence. C's low-level OSE NaN probe bypasses the public finite mask. No public NaN bug inferred.|
|C sparse timing|Ten epochs with gaps and unequal errors. No-moon sinusoidal TTV yields post-deletion p≈6.24e−146. Shrunk alignment residual at measured centers ≤.664 min. Gaussian depth integral differs by 1.35e−12 or less in −2 log L.|Strong timing is not moon-specific. Quadrature confirms scalar algebra.|
|P, [physical.py](reproducers/physical.py), [output](physical.txt)|Eight 100d epochs about a solar star. Jupiter mass, central circular edge-on binary, exact two-circle uniform brightness intersections against star, omit partial mutual overlaps. Moon M,R in Earth units (1,1),(4,2),(14,4), 6,6.001,11.31 cycles/orbit. Peak across-epoch flux scatter ≈0,133,2549 ppm. With fixed true templates and 500 ppm errors all pass consistency. Inflating seven epochs’ errors ×100 gives Erest=.026,.404,1.683, all untestable.|No fitted planet optimization, long-term stability guarantee or full detection claim. Also independently simulates C01, tests C07 in a temporary directory, checks saved mass support and C3 geometry.|
|E, [edges.py](reproducers/edges.py), [output](edges.txt)|Synthetic FITS with NaNs, zero error, quality bit 32, duplicated time. 125 retained, one dump, sorted, order-sensitive conflict. At 3 v2, aligned_s and drop1 accept, below by 10⁻⁶ fail. Depth exactly 5 unflagged, +10⁻⁵ flags. Installed detect retry counterexample D09.|Mock sampler and stop before result formatting. No installed file changes.|
|S, [support.py](reproducers/support.py)|C16 checks nominal and archived refitted support on four mission grids.|Missing refitted geometry is not imputed.|
|Independent check of C01|[KOI-3444.01](LEGACY.md) raw reconstruction and independent computation agree to displayed precision. Median null statistic 5.222, 64.255% exceed 5, 4/20000 reach observed 7.510.|The screen threshold is biased even though this particular planet remains unusual.|
|Independent checks of L01, D08, V01|Direct predictive covariance agrees with RSS difference at two targets. Pixel and strip integrals agree to .002 ppm. Gamma-function implementation reproduces 57/202 expanded control and two prospective epoch rejections.|These check code paths and arithmetic, not truth labels.|

## Regression suite

28 root tests passed (54.138 s), plus 15 frozen screen3 tests (0.600 s). Tests cover explicit cancellation, switch selection, host partitions, scorecard bookkeeping, resume keys, fallback numerics, selected covariance and Pandora extension paths. tests/test_pandora_integration.py:32–76 mostly checks agreement with the same Pandora machinery or a pointwise rejection. It does not integrate a nonzero-width cap over the omitted tail. Tests using stubbed candidate decisions cannot expose physical model errors or the calibration of selected statistics. C, P, E, S and the supplements are a diagnostic baseline to convert into regression assertions after specifying corrected behavior.
