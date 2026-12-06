"""Tests: plant, wfb, ust_hrm, ift (Milestone 1)."""
import unittest

import numpy as np

from sfts0.plant import PlantConfig, simulate_plant
from sfts0.model import ResonatorConfig
from sfts0.wfb import WFBConfig, bridging, h_of_psi
from sfts0.ust_hrm import build_surface, harmonic_project, spectral_filter
from sfts0.ift import FIELD_NAMES, reaction, simulate_fields, spectral_coefficients


class TestPlant(unittest.TestCase):
    def test_energy_ledger_closes(self):
        r = simulate_plant(PlantConfig(), t_end=1.0, n=1001)
        self.assertLess(float(np.max(np.abs(r["energy_residual_j"]))), 1e-5)

    def test_momentum_closes_with_internal_forces(self):
        cfg = PlantConfig()
        r = simulate_plant(cfg, t_end=1.0, n=1001)
        drift = float(np.max(np.abs(r["momentum"] - r["momentum"][0])))
        self.assertLess(drift, 1e-7)

    def test_heating_monotone_and_delay_reported(self):
        r = simulate_plant(PlantConfig(), t_end=1.0, n=501)
        self.assertTrue(np.all(np.diff(r["temperature_k"]) >= -1e-12))
        self.assertAlmostEqual(r["propagation_delay_s"], 0.05 / 299_792_458.0)


class TestWFB(unittest.TestCase):
    def setUp(self):
        rng = np.random.default_rng(7)
        self.psi = rng.normal(size=(3, 6, 6, 6)) + 1j * rng.normal(size=(3, 6, 6, 6))
        self.cfg = WFBConfig()

    def test_vacuum_limit(self):
        out = bridging(np.zeros((3, 4, 4, 4), dtype=complex), self.cfg, spacing=0.1)
        self.assertEqual(out["B"], 0.0)
        self.assertEqual(out["mode"], "diagnostic_only")
        self.assertFalse(out["affects_motion"])

    def test_common_phase_invariance(self):
        h1 = h_of_psi(self.psi, self.cfg)
        h2 = h_of_psi(self.psi * np.exp(1j * 0.7), self.cfg)
        self.assertLess(float(np.max(np.abs(h1 - h2))), 1e-10)

    def test_alignment_bounded(self):
        out = bridging(self.psi, self.cfg, spacing=0.1, kvec=(2.0, 1.0, 0.0))
        self.assertLessEqual(abs(out["alignment"]), 1.0 + 1e-12)

    def test_quadrature_converges(self):
        # Smooth analytic field on the SAME domain [0,1]^3, two grids:
        # B must converge as the grid refines (quadrature check).
        def psi_on_grid(n):
            ax = np.linspace(0.0, 1.0, n)
            gx, gy, gz = np.meshgrid(ax, ax, ax, indexing="ij")
            env = np.exp(-((gx - 0.5) ** 2 + (gy - 0.5) ** 2
                           + (gz - 0.5) ** 2) / 0.08)
            return np.array([env * np.exp(1j * ph) for ph in (0.0, 0.9, 2.1)])
        b8 = bridging(psi_on_grid(8), self.cfg, spacing=1 / 7)["B"]
        b16 = bridging(psi_on_grid(16), self.cfg, spacing=1 / 15)["B"]
        self.assertLess(abs(b16 - b8), 0.05 * max(1.0, abs(b16)))


class TestUST(unittest.TestCase):
    def test_topology_all_genera(self):
        for g in (0, 1, 5, 12):
            s = build_surface(g)
            chk = s.checks()
            self.assertEqual(chk["betti"], (1, 2 * g, 1), f"g={g}")
            self.assertEqual(chk["euler"], 2 - 2 * g)
            self.assertLess(chk["boundary_of_boundary_max"], 1e-12)
            self.assertTrue(chk["closed"] and chk["oriented"] and chk["links_single_circle"])

    def test_harmonic_projection_preserved_by_filter(self):
        s = build_surface(1)
        rng = np.random.default_rng(3)
        j = rng.normal(size=len(s.edges)); j /= np.linalg.norm(j)
        filt = spectral_filter(s.L1, np.sqrt(10.0), j)
        hp = harmonic_project(s.L1, j)
        drift = float(np.linalg.norm(harmonic_project(s.L1, filt) - hp))
        self.assertLess(drift, 1e-8)


class TestIFT(unittest.TestCase):
    def test_field_order_and_coefficients(self):
        self.assertEqual(FIELD_NAMES[0], "Architect")
        self.assertEqual(FIELD_NAMES[-1], "Finisher")
        p = spectral_coefficients(np.array([0.0, 1.0, 4.0]))
        self.assertTrue(np.all(p >= 0))

    def test_reaction_bounded_forms(self):
        x = np.full((10, 5), 3.0)
        r = reaction(x)
        self.assertTrue(np.isfinite(r).all())

    def test_simulation_finite_with_ledger(self):
        s = build_surface(1)
        out = simulate_fields(s.L0, t_end=2.0)
        self.assertTrue(out["finite"])
        self.assertLess(out["ledger_residual_max"], 1e-4)


if __name__ == "__main__":
    unittest.main()
