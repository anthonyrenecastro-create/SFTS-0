"""SFTS-0.2 section 3: regression tests for the named defects.
Each test reproduces a defect found in SFTS-0 and pins the fix."""
import unittest

import numpy as np

from sfts0 import crp
from sfts0.supervisor import Context, GateError, Supervisor


def good_ctx(**kw):
    base = dict(inputs=np.array([0.1]), units=("m",), stored_j=10.0,
                required_j=1.0, plant_qualified=True, authorized=True)
    base.update(kw)
    return Context(**base)


class TestSupervisorRejectsInvalid(unittest.TestCase):
    def test_nan_stored_energy_rejected(self):
        # Defect: NaN stored energy passed the gate (NaN comparisons are
        # False, so `stored < required` never fired).
        sup = Supervisor()
        with self.assertRaises(GateError) as cm:
            sup.advance(good_ctx(stored_j=float("nan")))
        self.assertIn("energy", cm.exception.reason)

    def test_negative_and_infinite_energy_rejected(self):
        for bad in (-1.0, float("inf"), float("-inf")):
            sup = Supervisor()
            with self.assertRaises(GateError):
                sup.advance(good_ctx(stored_j=bad))

    def test_nan_required_and_stale_nan_rejected(self):
        sup = Supervisor()
        with self.assertRaises(GateError):
            sup.advance(good_ctx(required_j=float("nan")))
        sup = Supervisor()
        with self.assertRaises(GateError):
            sup.advance(good_ctx(observation_age_s=float("nan")))

    def test_nonmonotonic_timestamp_rejected(self):
        sup = Supervisor()
        sup.advance(good_ctx(timestamp_s=10.0))
        with self.assertRaises(GateError) as cm:
            sup.advance(good_ctx(timestamp_s=9.0))
        self.assertIn("timestamp", cm.exception.reason)


class TestGainLimits(unittest.TestCase):
    def test_fixed_gain_never_exceeds_kmax(self):
        # Defect: fixed3/fixed20 ignored kmax when kmax < the fixed gain.
        for kind in ("fixed3", "fixed20"):
            for x in (np.array([1.0, 1.0, 1.0]), np.array([-8.0, 7.0, 25.0])):
                _, gain, _ = crp.control(x, kind, kmax=2.0)
                self.assertLessEqual(gain, 2.0 + 1e-12)

    def test_run_lorenz_reports_gain_used(self):
        r = crp.run_lorenz(np.array([1.0, 1.0, 1.0]), "fixed20", kmax=5.0)
        self.assertLessEqual(r["max_gain_used"], 5.0 + 1e-12)


if __name__ == "__main__":
    unittest.main()
