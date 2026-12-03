import unittest
from unittest.mock import patch

import numpy as np

from exomoons import multi_replicate as replication


def known_moon_trials(n_trials):
    """Measure false refutations of known phases drawn independently of the reference samples."""
    truth_rng = np.random.default_rng(413)
    reference_rng = np.random.default_rng(947)
    phase = (np.arange(replication.N_PHASE) + 0.5) * 2 * np.pi / replication.N_PHASE
    sigma = np.array([0.002, 0.003, 0.001])
    sigma_t = 0.001
    wing = np.array([True, True, False])
    use = np.ones(3, dtype=bool)
    planet_flux = np.array([1.0, 1.0, 0.99])
    windows = []
    for offset in (0.0, 0.7):
        p = phase + offset
        dips = sigma * np.column_stack((-4 + 2 * np.cos(p), -4 + 2 * np.sin(p), 2 * np.cos(2 * p)))
        timing = 8 * sigma_t * np.sin(p)
        windows.append((use, wing, dips, timing))

    detectable = dict.fromkeys(replication.VARIANTS, 0)
    refuted = dict.fromkeys(replication.VARIANTS, 0)
    with (
        patch.object(replication, "transit_models", side_effect=lambda g, m, k, transit, **kw: windows[transit["tc"]]),
        patch.object(replication, "planet_model", return_value=planet_flux),
    ):
        for _ in range(n_trials):
            data = []
            for idx, (_, _, dips, timing) in enumerate(windows):
                true_phase = truth_rng.integers(replication.N_PHASE)
                data.append(dict(tc=idx, f=planet_flux + dips[true_phase] + truth_rng.normal(scale=sigma), e=sigma,
                                 oc=timing[true_phase] + truth_rng.normal(scale=sigma_t), oc_err=sigma_t))
            result = replication.predictive({}, {}, 1.0, data, reference_rng)
            for variant, stats in result.items():
                detectable[variant] += stats["lnbf_inj_med"] > 3
                refuted[variant] += replication.verdict(stats) == "refuted"
    return detectable, refuted


class ReplicationTest(unittest.TestCase):
    def test_projected_reference_scores_match_direct_likelihood(self):
        templates = np.array([[-1.0, -2.0], [-3.0, 0.0], [1.0, -4.0]])
        residual = np.array([0.3, -1.5])
        phases = np.array([0, 2, 1, 0])
        rng = np.random.default_rng(42)
        scores = replication._phase_scores(residual, templates, phases, rng)

        basis, _ = np.linalg.qr(templates.T)
        rng = np.random.default_rng(42)
        noise = rng.standard_normal((len(phases), basis.shape[1])) @ basis.T
        data = np.vstack((residual, templates[phases] + noise))
        chi2_moon = ((data[:, None, :] - templates) ** 2).sum(axis=2)
        chi2_planet = (data**2).sum(axis=1)
        np.testing.assert_allclose(scores, (chi2_planet[:, None] - chi2_moon) / 2)

    def test_exact_moon_is_consistent(self):
        dip = -0.25
        sigma = abs(dip) / np.sqrt(10)
        mask = np.array([True])
        templates = np.full((replication.N_PHASE, 1), dip)
        timing = np.zeros(replication.N_PHASE)
        data = [dict(f=np.array([1 + dip]), e=np.array([sigma]), oc=np.nan, oc_err=np.nan)]
        with patch.object(replication, "transit_models", return_value=(mask, mask, templates, timing)):
            result = replication.predictive({}, {}, 1.0, data, np.random.default_rng(11), visits=True)
            observed = replication.predictive({}, {}, 1.0, data, None, visits=True)

        for variant in ("phot", "wing", "full"):
            with self.subTest(variant=variant):
                self.assertAlmostEqual(result[variant]["lnbf_obs"], 5.0)
                self.assertEqual(observed[variant]["lnbf_obs"], result[variant]["lnbf_obs"])
                self.assertAlmostEqual(result[variant]["lnbf_inj_med"], 5.0, delta=0.5)
                self.assertGreater(result[variant]["p_real"], 0.01)
                self.assertEqual(replication.verdict(result[variant]), "consistent")
        self.assertEqual(replication.verdict(result["timing"]), "uninformative")

    def test_false_refutation_rate_for_known_moons(self):
        n_trials = 5000
        detectable, refuted = known_moon_trials(n_trials)
        for variant in replication.VARIANTS:
            with self.subTest(variant=variant):
                self.assertEqual(detectable[variant], n_trials)
                rate = refuted[variant] / n_trials
                self.assertGreater(rate, 0.005)
                self.assertLess(rate, 0.015)
