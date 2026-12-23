from unittest import TestCase

import numpy as np

from exomoons.timing_audit import centers
from exomoons.timing_followup import predict
from exomoons.timing_score import matched_indices, scan


class TimingAuditTests(TestCase):
    def test_control_spacing(self):
        time = np.linspace(0, 27, 1000)
        grid = centers(time, 1.3, 3.98, 0.153)
        self.assertTrue(np.all(np.diff(grid) > 0.306))
        self.assertTrue(
            np.all(abs(grid[:, None] - (1.3 + 3.98 * np.arange(8))) > 0.306)
        )

    def test_controls_preserve_blocks_without_duplicate_windows(self):
        blocks = np.array(["a", "b", "a"])
        pool = np.array(["b", "a", "a", "a"])
        idx = matched_indices(blocks, pool, 300, np.random.default_rng(42))
        self.assertTrue(np.all(pool[idx] == blocks))
        self.assertTrue(np.all(idx[:, 0] != idx[:, 2]))
        with self.assertRaises(ValueError):
            matched_indices(blocks, pool[:2], 3, np.random.default_rng(42))

    def test_gain_agrees_with_direct_least_squares(self):
        rng = np.random.default_rng(128)
        epoch = np.array([-8, -5, -4, 0, 2, 4, 7, 9, 13])
        values = rng.normal(size=(4, len(epoch), 130))
        values[2:] = np.exp(values[2:])
        stats, f = scan(epoch, 0.014, values)
        for j in (0, 129):
            data = values[:, :, j]
            _, _, _, base = predict(
                epoch, 0.014, data, np.ones(len(epoch), bool), "linear"
            )
            _, peak, _, loss = predict(
                epoch, 0.014, data, np.ones(len(epoch), bool), "moon"
            )
            self.assertAlmostEqual(base - loss, stats[2, j], places=7)
            if j == 0:
                self.assertEqual(peak, f)
        self.assertTrue(np.all(stats[2] <= stats[:2].sum(axis=0) + 1e-8))

    def test_injected_quadrature_phase_and_alias(self):
        epoch = np.arange(25)
        f = 8 + 35.5 / (8 * 24)
        angle = 2 * np.pi * f * epoch + 0.8
        h = np.pi * f * 0.012
        values = np.array(
            [
                4 + 0.2 * epoch + 8 * np.cos(angle) * np.cos(h),
                -3 - 16 * np.sin(angle) * np.sin(h),
                np.ones(25),
                np.ones(25),
            ]
        )
        stats, recovered = scan(epoch, 0.012, values[:, :, None])
        self.assertAlmostEqual(f, recovered)
        self.assertAlmostEqual(stats[2, 0], stats[:2, 0].sum())

    def test_strict_five_percent(self):
        from exomoons.timing_score import trigger

        self.assertTrue(trigger(0.005, 0.038))
        self.assertFalse(trigger(0.05, 0.01))
        self.assertFalse(trigger(0.01, 0.05))

    def test_boundary_optimum_is_refit(self):
        from exomoons.timing_score import disk_solution

        H = np.array([[4.0, 1.0], [1.0, 2.0]])
        g = np.array([5.0, -2.0])
        c = np.array(disk_solution(4.0, 1.0, 2.0, 5.0, -2.0, 0.5))
        self.assertAlmostEqual(np.linalg.norm(c), 0.5)
        residual = g - H @ c
        self.assertGreater(residual @ c, 0.0)
        np.testing.assert_allclose(residual, c * (c @ residual) / 0.25, atol=1.0e-9)

    def test_constrained_control_search_and_peak_order(self):
        from exomoons.timing_score import CAPS

        rng = np.random.default_rng(42)
        epoch = np.arange(13)
        values = rng.normal(size=(4, len(epoch), 130))
        values[:2] *= 12
        values[2:] = np.exp(values[2:])
        peaks = []
        bounds = (11.0, 0.23)
        stats, freq = scan(epoch, 0.02, values, bounds, CAPS, peaks)
        self.assertTrue(np.all(np.diff(stats[2:], axis=0) <= 1e-8))
        self.assertEqual(freq, peaks[0]["frequency"])
        for i, cap in enumerate(CAPS):
            solutions = [p for p in peaks if p["cap"] == cap]
            self.assertEqual(len({p["frequency"] for p in solutions}), 5)
            self.assertAlmostEqual(solutions[0]["joint"], stats[2 + i, 0])
            self.assertEqual(
                solutions[0]["p_joint"],
                (1 + np.sum(stats[2 + i, 1:] >= stats[2 + i, 0])) / 130,
            )
            for col in (0, 129):
                _, f, amp, loss = predict(
                    epoch,
                    0.02,
                    values[:, :, col],
                    np.ones(13, bool),
                    "moon",
                    bounds,
                    cap,
                )
                hill = (3 / f**2) ** (1 / 3)
                self.assertGreaterEqual(hill, bounds[1])
                self.assertLessEqual(hill, 0.4895)
                self.assertLessEqual(amp, cap * bounds[0] * hill + 1e-8)
                self.assertAlmostEqual(
                    loss, stats[:2, col].sum() - stats[2 + i, col], places=6
                )
