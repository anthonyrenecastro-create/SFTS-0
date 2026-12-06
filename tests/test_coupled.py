"""Tests: coupled field engine + field-matter engine (0.2 sections 4-5)."""
import unittest

import numpy as np

from sfts0.coupled_field import (CoupledField, WFBMode, coarse_grain,
                                 observable_projection)
from sfts0.ust_hrm import build_surface
from sfts0 import field_matter as fm


class TestCoupledField(unittest.TestCase):
    def test_diagnostic_mode_reports_no_motion_effect(self):
        cf = CoupledField(build_surface(1), mode=WFBMode.DIAGNOSTIC_ONLY)
        out = cf.run(t_end=2.0)
        self.assertFalse(out["wfb"]["affects_motion"])
        self.assertFalse(out["ledgers_combined"])

    def test_effective_coupling_requires_mode_and_is_bounded(self):
        cf = CoupledField(build_surface(1), mode=WFBMode.DIAGNOSTIC_ONLY)
        with self.assertRaises(RuntimeError):
            cf.effective_coupling()
        cf2 = CoupledField(build_surface(1), mode=WFBMode.EFFECTIVE_INTERACTION)
        ec = cf2.effective_coupling()
        self.assertLessEqual(abs(ec["alignment"]), 1.0)
        self.assertFalse(ec["is_force"])

    def test_projection_and_coarse_grain(self):
        s = build_surface(5)
        rng = np.random.default_rng(4)
        proj = observable_projection(s, rng.normal(size=len(s.edges)))
        self.assertAlmostEqual(proj["harmonic_fraction"]
                               + proj["nonharmonic_fraction"], 1.0, places=6)
        self.assertEqual(proj["protected_modes"], 10)
        x = rng.normal(size=len(s.vertices))
        self.assertLess(np.linalg.norm(coarse_grain(s.L0, x, 1.0)),
                        np.linalg.norm(x) + 1e-9)


class TestFieldMatter(unittest.TestCase):
    def test_ledgers_close_conventional(self):
        r = fm.simulate(fm.FieldMatterConfig())
        self.assertLess(float(np.max(np.abs(r["energy_residual_j"]))), 1e-6)
        self.assertLess(float(np.max(np.abs(r["momentum_residual"]))), 1e-8)

    def test_zero_interaction_free_motion(self):
        cfg = fm.FieldMatterConfig(k_internal=0.0, k_conv=0.0, drive_n=0.0,
                                   k_support=0.0, c_internal=0.0,
                                   c_support=0.0)
        r = fm.simulate(cfg, y0=np.array([0.0, 0.3, -0.05, 0.0]), t_end=1.0)
        # Payload drifts uniformly; momentum exactly conserved (no support).
        self.assertLess(float(np.max(np.abs(r["momentum"] - r["momentum"][0]))), 1e-9)
        self.assertAlmostEqual(float(r["xp"][-1]), 0.3, places=6)

    def test_hyp_force_is_potential_gradient(self):
        cfg = fm.FieldMatterConfig(e_int_j=1e-6, alignment=0.7, omega=3.0)
        r_, t_, eps = 0.08, 0.4, 1e-7
        fd = (fm.u_hyp(r_ + eps, t_, cfg) - fm.u_hyp(r_ - eps, t_, cfg)) / (2 * eps)
        self.assertAlmostEqual(fd, fm.du_hyp_dr(r_, t_, cfg), places=10)

    def test_hyp_zero_recovers_conventional_exactly(self):
        a = fm.simulate(fm.FieldMatterConfig(e_int_j=0.0, alignment=0.9))
        b = fm.simulate(fm.FieldMatterConfig(e_int_j=0.0, alignment=-0.4))
        self.assertEqual(float(np.max(np.abs(a["xp"] - b["xp"]))), 0.0)

    def test_hyp_energy_ledger_closes_with_field_channel(self):
        cfg = fm.FieldMatterConfig(e_int_j=2e-6, alignment=0.8, omega=5.0)
        r = fm.simulate(cfg)
        self.assertLess(float(np.max(np.abs(r["energy_residual_j"]))), 1e-6)
        self.assertLess(float(np.max(np.abs(r["momentum_residual"]))), 1e-8)


if __name__ == "__main__":
    unittest.main()
