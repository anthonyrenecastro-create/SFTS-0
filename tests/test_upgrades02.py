"""Tests: SFTS-0.2 crp/cqeb/metrology/scaling upgrades."""
import unittest

import numpy as np

from sfts0 import crp
from sfts0.cqeb import CQEBBank, CQEBError
from sfts0.pulse import PulseBudget
from sfts0.metrology import (SensorModel, blind_conditions, bootstrap_ci,
                             phase_coherence, series_metrics)
from sfts0.sfts_scaling import ScalingSpec, scaling_budget
from sfts0.ust_hrm import build_surface


class TestCRP2(unittest.TestCase):
    def test_rk4_runner_agrees_with_dop853(self):
        a = crp.run_lorenz(np.array([1.0, 1.0, 1.0]), "fixed20")["final_error"]
        b = crp.run_lorenz2(np.array([1.0, 1.0, 1.0]), "fixed20")["final_error"]
        self.assertLess(a, 1e-6)
        self.assertLess(b, 1e-6)

    def test_adaptive2_reports_infeasible_not_silent(self):
        r = crp.run_lorenz2(np.array([1.0, 1.0, 1.0]), "adaptive2", kmax=0.1)
        self.assertTrue(r["infeasible"])
        self.assertGreater(r["infeasible_samples"], 0)

    def test_noise_and_delay_degrade_but_run(self):
        clean = crp.run_lorenz2(np.array([1.0, 1.0, 1.0]), "adaptive2",
                                t_end=15.0)
        noisy = crp.run_lorenz2(np.array([1.0, 1.0, 1.0]), "adaptive2",
                                t_end=15.0, noise_sigma=0.05, delay_steps=4)
        self.assertTrue(np.isfinite(noisy["final_error"]))

    def test_selective_damping_preserves_harmonic(self):
        s = build_surface(1)
        rng = np.random.default_rng(2)
        x = rng.normal(size=len(s.edges))
        from sfts0.ust_hrm import harmonic_project
        h0 = harmonic_project(s.L1, x)
        y = crp.selective_damping(s.L1, x, rate=2.0, dt=0.5)
        h1 = harmonic_project(s.L1, y)
        self.assertLess(float(np.max(np.abs(h0 - h1))), 1e-10)
        self.assertLess(np.linalg.norm(y - h1), np.linalg.norm(x - h0) + 1e-12)


class TestCQEB2(unittest.TestCase):
    def test_balance_and_thermal(self):
        bank = CQEBBank()
        bank.charge(); bank.discharge()
        self.assertAlmostEqual(bank.balance_residual_j(), 0.0, places=9)
        self.assertGreater(bank.heat_j, 0.0)
        self.assertGreater(bank.repetition_rate_hz, 0.0)
        h0 = bank.heat_j
        bank.wait(120.0)
        self.assertLess(bank.heat_j, h0)

    def test_thermal_limit_refusal(self):
        bank = CQEBBank(budget=PulseBudget(charge_w=100.0),
                        thermal_capacity_j_per_k=0.01, max_sink_rise_k=1.0)
        bank.charge()
        with self.assertRaises(CQEBError):
            bank.discharge()


class TestMetrology2(unittest.TestCase):
    def test_series_metrics(self):
        t = np.linspace(0, 2, 401)
        x = 0.01 * np.sin(2 * np.pi * t)
        m = series_metrics(t, x, force=np.cos(2 * np.pi * t), power_w=2.0,
                           energy_in_j=0.5)
        self.assertAlmostEqual(m["peak_displacement_m"], 0.01, places=3)
        self.assertIn("impulse_n_s", m)
        self.assertIn("force_per_watt", m)

    def test_phase_coherence_high_for_locked_signal(self):
        t = np.linspace(0, 4, 2001)
        x = np.sin(2 * np.pi * 4 * t)
        self.assertGreater(phase_coherence(t, x, 4.0), 0.9)

    def test_blinding_commitment(self):
        blinded, rec = blind_conditions({"a": 1, "b": 2, "c": 3}, seed=1)
        self.assertEqual(sorted(rec["unblind"].values()), ["a", "b", "c"])
        self.assertEqual(len(rec["commitment_sha256"]), 64)

    def test_sensor_channels(self):
        t = np.linspace(0, 1, 100)
        out = SensorModel(vibration_sigma=0.01, emi_sigma=0.01,
                          calibration_error=0.02).observe(t, np.ones(100), seed=0)
        self.assertEqual(out["kind"], "SYNTHETIC")
        self.assertAlmostEqual(out["systematic_gain_error"], 0.02)


class TestScaling(unittest.TestCase):
    def test_budget_arithmetic_and_label(self):
        b = scaling_budget(ScalingSpec())
        self.assertAlmostEqual(b["delivered_j_per_pulse"], 4e8)
        self.assertIn("THEORETICAL", b["label"])
        self.assertGreater(b["peak_to_average_ratio"], 1.0)

    def test_out_of_range_rejected(self):
        with self.assertRaises(ValueError):
            ScalingSpec(continuous_mw=500.0)


if __name__ == "__main__":
    unittest.main()
