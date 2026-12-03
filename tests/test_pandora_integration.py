from unittest import TestCase

import numpy as np
import pandoramoon as pandora
from pandoramoon import sampling
from pandoramoon import search as pandora_search
from pandoramoon.constants import M_JUP, R_SUN

from exomoons import depthfit, gauntlet2


class PandoraIntegrationTests(TestCase):
    def setUp(self):
        # Two epochs with different flux and uncertainties and a gap in the second epoch.
        cadence = np.r_[np.arange(-30, 31), np.arange(-31, -3), np.arange(2, 33)]
        self.groups = np.repeat(["a", "b"], [61, 59])
        self.time = 0.013 + 0.015 * cadence + np.where(self.groups == "a", 0, 10)
        self.flux = 1 - np.where(self.groups == "a", 0.009, 0.012) * np.exp(-(cadence / 4) ** 2)
        self.err = np.where(self.groups == "a", 0.0007, 0.0011)
        self.priors = dict(u1=0.4, u2=0.25, R_star=R_SUN, per_bary=10.0, a_bary=20.0,
                           r_planet=0.1, b_bary=0.35, t0_bary=0.0, M_planet=M_JUP,
                           t0_bary_offset=pandora.Uniform(-0.02, 0.02), r_moon=0.02,
                           per_moon=1.1, tau_moon=0.22, Omega_moon=0.0, i_moon=90.0,
                           M_moon=pandora.Uniform(1e24, 3e26))

    def likelihood(self, factor):
        offsets = 0.015 * ((np.arange(factor) + 0.5) / factor - 0.5)
        time = (self.time[:, None] + offsets).ravel()
        return pandora.Likelihood(time, self.flux, self.err, epoch_distance=10.0,
                                  supersampling_factor=factor)

    def test_fixed_depth_matches_pandora_likelihood_and_model_flux(self):
        self.assertIs(pandora_search.model_flux, depthfit._model_flux)
        for factor in (1, 5):
            plain = self.likelihood(factor)
            grouped = depthfit.likelihood(plain.time, self.flux, self.err, 10.0, factor,
                                          self.groups, {"a": 0.0, "b": (0.0, 0.0, 0.2)})
            for kind in ("planet", "moon"):
                reference = sampling._Model(plain, self.priors, kind, False, 0.0)
                standard = pandora_search._Model(plain, self.priors, kind, False, 0.0)
                fixed = pandora_search._Model(grouped, self.priors, kind, False, 0.0)
                self.assertIs(standard.ll, reference.ll)
                self.assertIs(fixed.ll, depthfit._loglike_depth)
                for position in (0.2, 0.7):
                    with self.subTest(factor=factor, model=kind, position=position):
                        cube = np.full(reference.ndim, position)
                        expected = reference.ll(cube, reference.D)
                        self.assertTrue(np.isfinite(expected))
                        self.assertNotEqual(expected, sampling.LOGZERO)
                        self.assertAlmostEqual(standard.ll(cube, standard.D), expected, delta=1e-8)
                        self.assertAlmostEqual(fixed.ll(cube, fixed.D), expected, delta=1e-8)

                        theta, _ = reference.native(cube[None, :])
                        params = dict(zip(sampling.PLANET_NAMES + sampling.MOON_NAMES, theta[0]))
                        flux = depthfit._model_flux0(plain, params)
                        self.assertLess(float(flux.min()), 0.995)
                        np.testing.assert_array_equal(pandora_search.model_flux(plain, params), flux)
                        np.testing.assert_allclose(pandora_search.model_flux(grouped, params), flux, rtol=0, atol=1e-14)
                        self.assertAlmostEqual(depthfit.loglike(grouped, params), expected, delta=1e-8)

    def test_density_cap_rejects_dense_moon_and_leaves_other_likelihoods_unchanged(self):
        plain, capped = self.likelihood(5), self.likelihood(5)
        capped.rho_cap = gauntlet2.RHO_CAP
        for kind in ("planet", "moon"):
            reference = sampling._Model(plain, self.priors, kind, False, 0.0)
            model = pandora_search._Model(capped, self.priors, kind, False, 0.0)
            self.assertIs(model.ll, gauntlet2._loglike_cap if kind == "moon" else reference.ll)
            for position in (0.2, 0.95):
                with self.subTest(model=kind, position=position):
                    cube = np.full(reference.ndim, position)
                    expected = reference.ll(cube, reference.D)
                    self.assertTrue(np.isfinite(expected))
                    self.assertNotEqual(expected, sampling.LOGZERO)
                    if kind == "moon" and position == 0.95:
                        self.assertEqual(model.ll(cube, model.D), sampling.LOGZERO)
                    else:
                        self.assertAlmostEqual(model.ll(cube, model.D), expected, delta=1e-8)
