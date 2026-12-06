"""Tests: qagle, crp, cqeb, metrology, supervisor (Milestone 2)."""
import tempfile
import unittest
from pathlib import Path

import numpy as np

from sfts0.ust_hrm import build_surface
from sfts0.qagle import covariant_energy, gauge_transform, simulate_qagle
from sfts0 import crp
from sfts0.cqeb import CQEBBank, CQEBError
from sfts0.pulse import PulseBudget
from sfts0.metrology import SensorModel, com_check, import_record_csv
from sfts0.supervisor import Context, GateError, State, Supervisor


class TestQAGLE(unittest.TestCase):
    def test_gauge_invariance(self):
        s = build_surface(1)
        rng = np.random.default_rng(11)
        psi = rng.normal(size=len(s.vertices)) + 1j * rng.normal(size=len(s.vertices))
        conn = rng.normal(size=len(s.edges))
        chi = rng.normal(size=len(s.vertices))
        e1 = covariant_energy(psi, s.edges, conn)
        psi2, conn2 = gauge_transform(psi, s.edges, conn, chi)
        e2 = covariant_energy(psi2, s.edges, conn2)
        self.assertLess(abs(e1 - e2), 1e-8)

    def test_run_finite_separate_ledger(self):
        s = build_surface(1)
        out = simulate_qagle(s.L0, np.zeros(len(s.vertices)), t_end=2.0)
        self.assertTrue(out["finite"])
        self.assertEqual(out["ledger"], "qagle-separate")
        self.assertLess(out["ledger_residual_max"], 1e-3)


class TestCRP(unittest.TestCase):
    def test_jacobian_matches_finite_difference(self):
        self.assertLess(crp.jac_fd_error(np.array([3.0, -2.0, 20.0])), 1e-4)

    def test_required_gain_zero_at_target(self):
        self.assertEqual(crp.required_gain(crp.TARGET), 0.0)

    def test_fixed_gain_converges_open_does_not(self):
        x0 = np.array([1.0, 1.0, 1.0])
        self.assertLess(crp.run_lorenz(x0, "fixed20")["final_error"], 1e-6)
        self.assertGreater(crp.run_lorenz(x0, "open")["final_error"], 1.0)

    def test_pid_runs_and_reduces_error(self):
        r = crp.run_lorenz(np.array([1.0, 1.0, 1.0]), "pid")
        self.assertLess(r["final_error"], 0.5)

    def test_low_cap_infeasible_and_reported(self):
        r = crp.run_lorenz(np.array([1.0, 1.0, 1.0]), "adaptive", kmax=0.1)
        self.assertFalse(r["feasible_at_cap"])
        self.assertGreater(r["max_required_gain"], 0.1)


class TestCQEB(unittest.TestCase):
    def test_charge_discharge_cycle(self):
        bank = CQEBBank()
        bank.charge()
        self.assertAlmostEqual(bank.stored_j, 1.125)   # starter budget
        out = bank.discharge()
        self.assertAlmostEqual(out["delivered_j"], 1.0)
        self.assertAlmostEqual(bank.stored_j, 0.0)

    def test_refusals(self):
        bank = CQEBBank()
        with self.assertRaises(CQEBError):
            bank.discharge()          # nothing stored
        bank.charge()
        with self.assertRaises(CQEBError):
            bank.charge()             # 2 x 1.125 J > 2 J usable capacity
        fast = CQEBBank(budget=PulseBudget(charge_w=100.0))
        fast.charge(); fast.discharge(); fast.charge()
        with self.assertRaises(CQEBError):
            fast.discharge()          # cooldown still active
        fast.wait(2.0)
        fast.discharge()              # after cooldown: fine


class TestMetrology(unittest.TestCase):
    def test_synthetic_labeled(self):
        t = np.linspace(0, 1, 50)
        out = SensorModel(noise_sigma=0.01).observe(t, np.sin(t), seed=1)
        self.assertEqual(out["kind"], "SYNTHETIC")
        self.assertGreater(out["uncertainty_1sigma"], 0)

    def test_com_algebraic_flag(self):
        m = np.array([1.0, 2.0]); pos = np.array([[0.0, 0.3]])
        rep = (m @ pos.T).ravel() / 3.0
        chk = com_check(m, pos.T, rep, independently_observed=False)
        self.assertEqual(chk["kind"], "ALGEBRAIC")
        self.assertLess(chk["max_abs_residual"], 1e-12)

    def test_csv_import(self):
        with tempfile.TemporaryDirectory() as d:
            p = Path(d) / "rec.csv"
            p.write_text("t,value,sigma\n0,1.0,0.1\n1,1.1,0.1\n")
            rec = import_record_csv(p)
            self.assertEqual(rec["kind"], "MEASUREMENT_RECORD")
            self.assertEqual(rec["n"], 2)


class TestSupervisor(unittest.TestCase):
    def good_ctx(self):
        return Context(inputs=np.array([0.1]), units=("m",), stored_j=10,
                       required_j=1, plant_qualified=True, authorized=True)

    def test_happy_path_full_cycle(self):
        sup = Supervisor()
        for _ in range(6):
            sup.advance(self.good_ctx())
        self.assertEqual(sup.state, State.SAFE)

    def test_each_gate_aborts_and_latches(self):
        bad = [Context(inputs=np.array([np.inf]), plant_qualified=True, authorized=True),
               Context(units=("furlong",), plant_qualified=True, authorized=True),
               Context(stored_j=0, required_j=5, plant_qualified=True, authorized=True),
               Context(plant_qualified=False, authorized=True),
               Context(plant_qualified=True, authorized=False),
               Context(observation_age_s=99, plant_qualified=True, authorized=True)]
        for ctx in bad:
            sup = Supervisor()
            with self.assertRaises(GateError):
                sup.advance(ctx)
            self.assertEqual(sup.state, State.ABORT)
            with self.assertRaises(GateError):
                sup.advance(self.good_ctx())   # latched
            sup.reset()
            self.assertEqual(sup.state, State.SAFE)


if __name__ == "__main__":
    unittest.main()
