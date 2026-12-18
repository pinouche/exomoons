import math
from pathlib import Path
from tempfile import TemporaryDirectory
from types import SimpleNamespace
from unittest import TestCase, mock

import numpy as np
from scipy.stats import chi2

from exomoons import gauntlet2 as g2, multi_joint as joint, pandora_adapter as adapter, search, transit, vet
from exomoons.provenance import photometry_identity


class ScienceTests(TestCase):
    def test_depth_null_and_missing_group(self):
        rng = np.random.default_rng(42)
        for n in (20, 160, 320):
            groups = np.arange(n) // 10
            for _ in range(100):
                error = rng.uniform(.7, 1.3, n)
                depth = 2 + error * rng.standard_normal(n)
                self.assertLess(max(vet.depth_contrasts(depth, error, groups)), 5)
        depth = np.where(groups == 1, 0., 10.)
        self.assertGreater(vet.depth_contrasts(depth, np.ones(n), groups)[1], 5)

    def test_centroid_needs_follow(self):
        for follow in (None, np.nan, 0., 3., -3., -3.001):
            flags = vet.flags(dict(z_centr_col_wing=4., z_centr_col_follow=follow), {})
            self.assertEqual("centr_col shift in wing" in flags, follow == -3.001)

    def test_shared_refits_use_v2_evidence(self):
        for part in ("wide", "depth", "gp", "w3", "seed2"):
            for value in (2.9999, 3., 3.0001):
                rec = {"cand_"+part: False, "dlnz_"+part: value}
                self.assertTrue(vet.part_rejects(part, rec, gauntlet="v1"))
                self.assertEqual(vet.part_rejects(part, rec, gauntlet="v2"), value < 3)
                self.assertFalse(rec["cand_"+part])

    def test_precision_and_missing(self):
        with mock.patch.dict(g2.ON, epoch=True, z=False, group=False), mock.patch.object(g2, "P_EPOCH_MIN", .01):
            r = dict(cons_n_epochs=2, cons_dof_epoch=2, cons_exp_rest=10)
            self.assertEqual(g2.consistency_verdict(r), "untestable")
            s = g2.noise_stats(dict(r, cons_epochs="1:9.996/200 2:10/10"), s2e=1., ke=0.)
            self.assertAlmostEqual(s["z_rest"], (9.996-200)/math.sqrt(800))

    def test_jitter_inverse_and_aliases(self):
        n = np.array([0., 2., 4., 7., 13.])
        y = np.array([1., -1., 1., 0., -1.])
        rss = np.linalg.norm(y - np.polyval(np.polyfit(n, y, 1), n))**2
        e = np.full_like(n,.1)
        self.assertAlmostEqual(joint.extra_scatter_limit(y,e,epochs=n)[1],
                               math.sqrt(rss/chi2.ppf(.05,len(n)-2)-.01))
        self.assertTrue(np.isnan(joint.timing_amplitude_limit(n,y,e,4.)))
        self.assertTrue(np.isfinite(joint.timing_amplitude_limit(n,y,e,4.31)))
        self.assertAlmostEqual(joint._mass_at_distance(1.,3.,100.),50.)

    def test_sampler_cap_and_ensemble(self):
        planet = dict(logz=0., logzerr=.2)
        moons = [dict(logz=math.log(.8*.3), logzerr=.3)]*2
        b, err, spread = adapter._combine(planet, moons, .2, math.log(.3))
        self.assertAlmostEqual(b, 0.)
        self.assertAlmostEqual(err, .8*math.sqrt(.2**2+.3**2/2))
        self.assertEqual(spread, 0.)
        attempts, kept = adapter._runs(planet, lambda j: dict(logz=0. if j else -100.), 1, 0.)
        self.assertEqual((len(attempts),len(kept)), (2,1))
        with self.assertRaises(RuntimeError):
            adapter._runs(planet, lambda j: dict(logz=-100.), 1, 0.)

    def test_radius_support(self):
        p = SimpleNamespace(rs=1., ms=1., mp_source="catalog(NEA)", mp_me=300.)
        g = dict(P=10., T0=5., P_err=.0001, k=12*search.R_EARTH/search.R_SUN, T14=.2)
        for wide in (True, False):
            pr, _, _ = search.planet_priors(p,g,[5.,15.],wide)
            self.assertLess(pr["r_moon"].lo, g["k"]/12)
            self.assertGreater(pr["r_moon"].hi, g["k"]/12)

    def test_failed_optimizer_and_negative_depth(self):
        t = np.linspace(-.2,.2,61)
        ones = np.ones_like(t)
        with mock.patch.object(transit, "least_squares", return_value=SimpleNamespace(success=False)):
            self.assertIsNone(transit.fit_global(t,ones,.001*ones,120*ones,0.,10.,.1,.2,(.4,.2)))
        shape = (np.abs(t)<.06).astype(float)
        cost, delta = transit._chi2_linear(t, shape*.1, ones, shape[None,:])
        self.assertAlmostEqual(delta[0],0.)
        self.assertAlmostEqual(cost[0],.01*np.sum((shape-shape.mean())**2))

    def test_joint_profile_on_integrated_planet(self):
        t = np.linspace(-.25,.25,101)
        cad = np.full_like(t,200.)
        params = dict(T0=0.,P=10.,k=.08,aR=20.,b=.3,u1=.4,u2=.2,T14=.17,depth=.008)
        template = transit.Template(params,[200.])
        flux = 1 - .008*template((t-.01)/1.15,cad)
        result = transit.fit_single(t,flux,np.full_like(t,.0001),cad,template,0.,.25,.08)
        self.assertAlmostEqual(result["Tc"],.01,places=5)
        self.assertAlmostEqual(result["s"],1.15,places=4)
        self.assertGreaterEqual(result["Tc_err"], result["Tc_err_curv"])

    def test_overwrite_and_fingerprint(self):
        with TemporaryDirectory() as d, mock.patch.object(search, "OUT", Path(d)):
            search.save_products("a",{},[dict(epoch=5)],dict(ctrl=[1],profile={}),{})
            path = Path(d)/"a"/"ose.npz"
            first = photometry_identity([path])
            search.save_products("a",{},[],None,{})
            self.assertTrue(vet._transits("a").empty)
            self.assertFalse(path.exists())
            self.assertNotEqual(first,photometry_identity([path]))

    def test_visit_and_alignment_rank(self):
        from exomoons import multi_visit
        t = np.linspace(-.25,.25,160)
        cad = np.full_like(t,120.)
        g = dict(T0=0.,P=10.,k=.08,aR=20.,b=.3,u1=.4,u2=.2,T14=.17,depth=.008)
        template = transit.Template(g,[120.])
        v = dict(t=t, f=1-.008*template((t-.01)/1.15,cad),e=np.full_like(t,.0001),
                 cad_s=120.,seg=np.zeros(len(t)),extra=np.empty((len(t),0)))
        result = multi_visit.fit_visit(v,template,g,0.,.08,clip=False)
        self.assertAlmostEqual(result[0]["Tc"],.01,places=5)
        self.assertAlmostEqual(result[0]["s"],1.15,places=4)
        design = np.column_stack((np.ones(5),np.arange(5.)))
        self.assertAlmostEqual(g2._dl_tau2(np.array([1.,-2.,1.,0.,0.]),np.ones(5),design),1.)

    def test_symmetric_retry_and_vote(self):
        for first in (2.9,3.1):
            values = [first, 2., 4., 5.]
            samples = [dict(settings=dict(threshold=3.), dlnz=v, candidate=v>3, cpu=1,wall=1,calls=1)
                       for v in values]
            with mock.patch.object(adapter,"detect",side_effect=samples):
                r = adapter.detect_screen(None,None,seed=1,need="candidate",min_dlnz=3.,single_epoch=None,
                                          median=True,margin=.5,runs=3,recall=.999)
            self.assertEqual((r["candidate_votes"],r["seed_spread"],r["dlnz"],r["calls"]),(2,3.,4.,4))

    def test_ephemeris_large_epoch_offset(self):
        epoch = 1.e7 + np.array([0.,1.,3.,5.])
        t = 3200 + .8*(epoch-epoch.min())
        (_, period), _, residual = joint.linfit(epoch,t,np.full(4,.0001))
        self.assertAlmostEqual(period,.8,places=10)
        np.testing.assert_allclose(residual,0.,atol=1.e-10)

    def test_injection_diagnostics_do_not_assume_recovery(self):
        from exomoons import inject
        truth = dict(r_moon_re=1.,moon_depth_ppm=100.,M_moon_me=1.,per_moon_d=2.)
        result = dict(prior_r_moon_lo=0.,prior_r_moon_hi=.009,moon_per_moon_med=4.)
        report = inject.recovery_diagnostics(truth,result)
        self.assertEqual(report,dict(r_moon_in_prior=False,per_moon_median_over_truth=2.))

    def test_calibration_domain_and_mission(self):
        from exomoons.config import MISSION
        base = {key:getattr(g2,key) for key in g2._CALIBRATION_DEFAULTS}
        for change in (dict(P_GROUP_MIN=2.),dict(E_MIN=g2.E_MIN+1),dict(mission=MISSION+"x")):
            with self.assertRaises(ValueError):
                g2.load_calibration(base | change)
