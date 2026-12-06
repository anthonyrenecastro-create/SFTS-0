import unittest
from dataclasses import replace
import numpy as np
from sfts0 import Config,Plant,PulseBudget,hybridization
class TestSFTS0(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.c=Config(duration_s=3.)
        cls.data,cls.metrics=Plant(cls.c).run()
    def test_energy_ledger(self):
        self.assertLess(self.metrics['max_energy_residual_j'],1e-9)
    def test_null(self):
        d,m=Plant(replace(self.c,coupling_n_m=0)).run()
        self.assertLess(m['peak_payload_displacement_m'],1e-12)
    def test_recoil(self):
        self.assertTrue(np.array_equal(self.data['force_payload_n'],-self.data['force_reaction_n']))
        self.assertLess(self.metrics['max_reconstructed_momentum_residual'],1e-16)
    def test_wfb_diagnostic_not_force(self):
        d,m=Plant(replace(self.c,wfb_enabled=False)).run()
        np.testing.assert_array_equal(d['payload_displacement_m'],self.data['payload_displacement_m'])
    def test_phase_and_global_phase(self):
        a=np.array([1,1],complex)/np.sqrt(2); b=np.array([1,-1],complex)/np.sqrt(2)
        self.assertAlmostEqual(hybridization(a)-hybridization(b),.2)
        self.assertAlmostEqual(hybridization(a),hybridization(a*np.exp(.87j)))
        self.assertEqual(hybridization([0,0]),0.)
    def test_control_limits_and_ledger(self):
        for policy in ['fixed','adaptive']:
            c=replace(self.c,policy=policy)
            d,m=Plant(c).run(); self.assertLessEqual(m['peak_control_force_n'],c.control_force_cap_n+1e-15); self.assertLess(m['max_energy_residual_j'],1e-9)
    def test_refinement(self):
        d,m=Plant(replace(self.c,rtol=1e-11,atol=1e-14)).run()
        np.testing.assert_allclose(d['payload_displacement_m'],self.data['payload_displacement_m'],atol=1e-9,rtol=1e-3)
    def test_pulse_budget(self):
        p=PulseBudget().calculate(); self.assertAlmostEqual(p['source_j'],1.25); self.assertAlmostEqual(p['recharge_s'],1.25); self.assertAlmostEqual(p['loss_j'],.25)
        with self.assertRaises(ValueError): PulseBudget(usable_capacity_j=.1).calculate()
    def test_invalid_coupling(self):
        with self.assertRaises(ValueError): Plant(replace(self.c,coupling_n_m=1000.))
if __name__=='__main__': unittest.main()
