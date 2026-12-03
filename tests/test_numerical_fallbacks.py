from types import SimpleNamespace
from unittest import TestCase, mock

import numpy as np
from scipy.stats import chi2

from exomoons import gauntlet2, rank, search
from exomoons.physics import M_EARTH, M_JUP, R_EARTH, R_SUN, mass_from_radius


class PlanetMassFallbackTests(TestCase):
    def priors_at_radius(self, radius_re, mp_me=300.0, mp_source="predicted(ExoFOP)"):
        planet = SimpleNamespace(rs=0.8, ms=1.1, mp_me=mp_me, mp_source=mp_source)
        fit = dict(k=radius_re * R_EARTH / (planet.rs * R_SUN), T0=0.0, P=30.0, P_err=0.001, aR=40.0)
        priors, mass, _ = search.planet_priors(planet, fit, np.array([-0.1, 0.1]))
        return mass / M_EARTH, priors["M_moon"].hi / M_EARTH, search.moon_room(planet, fit, mass)[1]

    def test_fitted_radius_sets_prior_and_hill_radius_across_old_cutoff(self):
        mass_below, max_moon_below, hill_below = self.priors_at_radius(7.9)
        mass_above, max_moon_above, hill_above = self.priors_at_radius(8.0)
        self.assertAlmostEqual(mass_below, 48.0, delta=0.1)
        self.assertAlmostEqual(mass_above, 49.0, delta=0.1)
        self.assertAlmostEqual(max_moon_below, 0.5 * mass_below)
        self.assertAlmostEqual(max_moon_above, 0.5 * mass_above)
        self.assertAlmostEqual(hill_above / hill_below, np.cbrt(mass_above / mass_below))

    def test_valid_catalog_mass_takes_precedence(self):
        mass, max_moon, _ = self.priors_at_radius(8.0, mp_me=120.0, mp_source="catalog(NEA)")
        self.assertAlmostEqual(mass, 120.0)
        self.assertAlmostEqual(max_moon, 60.0)
        for missing in (None, np.nan, np.inf, 0.0):
            with self.subTest(missing=missing):
                mass, _, _ = self.priors_at_radius(8.0, mp_me=missing, mp_source="catalog(NEA)")
                self.assertAlmostEqual(mass, 49.0, delta=0.1)

    def test_transition_to_jupiter_mass_is_continuous(self):
        for radius in (10.0, 14.0):
            with self.subTest(radius=radius):
                below, above = mass_from_radius([radius - 1e-6, radius + 1e-6])
                self.assertLessEqual(below, above)
                self.assertAlmostEqual(below, above, delta=1e-3)
        self.assertAlmostEqual(float(mass_from_radius(15.0)), M_JUP / M_EARTH)

    def test_saved_best_fit_uses_its_original_window(self):
        context = dict(row={"fit_halfwidth_d": 0.4}, g={"T14": 0.15},
                       extra={"det_best": {"moon": {"M_planet": M_JUP}, "planet": {"M_planet": M_JUP}}})
        lcp = {"settings": {"fit_halfwidth": 0.4}}
        with mock.patch.object(gauntlet2, "window_likelihood", return_value=(None, lcp, None, None, None)) as windows, \
                mock.patch.object(gauntlet2, "consistency", return_value={}), \
                mock.patch.object(gauntlet2, "static_bump", return_value={}):
            gauntlet2.consist_part(context)
        windows.assert_called_once_with(context, wide=False, prep_kw={"fit_halfwidth": 0.4})


class TimingCalibrationTests(TestCase):
    def test_calibrates_references_above_old_bracket(self):
        statistic = np.full(30, 1000.0)
        scale = rank.chi2_scale(statistic, 5)
        self.assertAlmostEqual(scale, 1000.0 / chi2.ppf(0.5, 5), places=8)

    def test_median_cdf_with_mixed_degrees_of_freedom(self):
        dof = np.resize([5, 10], 30)
        statistic = 1e150 * chi2.ppf(np.resize([0.25, 0.75], 30), dof)
        scale = rank.chi2_scale(statistic, dof)
        self.assertAlmostEqual(np.median(chi2.cdf(statistic / scale, dof)), 0.5)

    def test_no_inflation_for_quiet_or_insufficient_references(self):
        self.assertEqual(rank.chi2_scale(np.ones(30), 5), 1.0)
        self.assertEqual(rank.chi2_scale([1000.0] + [-1.0] * 30, 5), 1.0)
