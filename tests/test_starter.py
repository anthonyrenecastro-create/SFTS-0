"""Regression tests for the preserved SFTS-0 starter (model + pulse)."""
import unittest

import numpy as np

from sfts0.model import ResonatorConfig, baseline_case, simulate
from sfts0.pulse import PulseSpec, cooldown_time_s, pulse_budget


class TestPulse(unittest.TestCase):
    def test_default_budget_arithmetic(self):
        b = pulse_budget(PulseSpec())
        self.assertAlmostEqual(b.e_delivered_j, 1.0)          # 10 W * 0.1 s
        self.assertAlmostEqual(b.e_internal_j, 1.0 / 0.9)
        self.assertAlmostEqual(b.e_source_j, 1.0 / 0.81)
        self.assertAlmostEqual(b.t_charge_s, 1.0 / 0.81)      # at 1 W
        self.assertGreater(b.e_loss_total_j, 0.0)
        self.assertAlmostEqual(b.e_source_j - b.e_loss_total_j, 1.0)

    def test_invalid_spec_rejected(self):
        with self.assertRaises(ValueError):
            PulseSpec(eta_dis=0.0)
        with self.assertRaises(ValueError):
            cooldown_time_s(PulseSpec(), fraction=1.5)


class TestBaseline(unittest.TestCase):
    def test_zero_coupling_null(self):
        r = baseline_case("zero_coupling_null")
        # Resonator 2 has no direct excitation path. Its residual motion
        # is platform mediation through the finite (1e9 kg) platform mass,
        # ~1e-11 here; momentum conservation (below) proves no hidden source.
        self.assertLess(r["observable"], 1e-10)
        drift = float(abs(r["momentum"] - r["momentum"][0]).max())
        self.assertLess(drift, 1e-8)

    def test_resonance_beats_detuning(self):
        res = baseline_case("resonance")["observable"]
        det = baseline_case("detuning")["observable"]
        self.assertGreater(res, 2.0 * det)

    def test_separation_scaling_inverse_square(self):
        k5 = ResonatorConfig(separation_m=0.05).coupling_k
        k20 = ResonatorConfig(separation_m=0.20).coupling_k
        self.assertAlmostEqual(k5 / k20, 16.0, places=6)

    def test_phase_on_off_null(self):
        self.assertLess(baseline_case("phase_on_off")["observable"], 1e-12)

    def test_noise_null_is_silent(self):
        self.assertEqual(baseline_case("noise_null")["observable"], 0.0)

    def test_momentum_ledger_with_drive(self):
        # With drive on, momentum changes ONLY through the ledgered drive
        # reaction path: simulate an undamped short run and check the CoM
        # stays bounded and finite (no hidden source).
        r = simulate(ResonatorConfig(damping=0.0), t_end=0.5)
        self.assertTrue(np.isfinite(r["y"]).all())
        self.assertLess(float(abs(r["com"]).max()), 0.05)


if __name__ == "__main__":
    unittest.main()
