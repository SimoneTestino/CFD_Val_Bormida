"""Manufactured section profiles with an independent, closed-form inventory."""
import unittest
from pathlib import Path
import importlib.util
import numpy as np

def load_profile():
    spec=importlib.util.spec_from_file_location("crosswind_profile",Path(__file__).with_name("profile.py"))
    m=importlib.util.module_from_spec(spec)
    spec.loader.exec_module(m)
    return m

p=load_profile()

class Balances(unittest.TestCase):
    def setUp(self):
        # The same two-step cycle twice. The short and long substeps have
        # different section fluxes and velocities. Each cycle admits 10 kg.
        self.z=np.array([12.,48.,72.,120.,160.,430.,700.])
        self.a=np.array([
            [.25,.25,1.5,.75,10,0,4,-6,0,0,1,1,273,410, 0,1,6,0,0,0,0],
            [1,.75,1.5,0,10,0,10,0,0,0,1,-1,273,410, 0,1,0,10,0,0,0],
            [1.25,.25,3,.75,10,0,4,-6,0,0,1,1,273,410, 0,1,6,0,0,0,0],
            [2,.75,3,0,10,0,10,0,0,0,1,-1,273,410, 0,1,0,10,0,0,0]
        ])

    def test_partial_and_full_integrals(self):
        first=p.section(self.a,self.z,0,1)
        second=p.section(self.a,self.z,1,2)
        both=p.section(self.a,self.z,0,2)
        for r in (first,second,both):
            self.assertTrue(p.ready(r))
            self.assertAlmostEqual(r["below_lip"],.1)
            self.assertAlmostEqual(r["mean_height_m"],.1*48+.15*72+.75*120)
            self.assertEqual(r["plane_kg"],r["mouth_kg"])
            self.assertAlmostEqual(r["air_net_mean_kg_s"],-.5)
            self.assertAlmostEqual(r["domain"]["change_kg"],r["mouth_kg"]-r["outlet_kg"])
            self.assertAlmostEqual(r["domain"]["relative"],0.)
            self.assertAlmostEqual(r["before_plane"]["relative"],0.)
        self.assertAlmostEqual(second["domain"]["start_kg"],1.5)
        self.assertEqual(both["plane_kg"],20.)
        self.assertEqual(p.difference(first,second)["flux_share_absolute_sum"],0.)

    def test_equal_and_opposite_mass_errors_fail(self):
        # End-inventory errors cancel. Absolute stepwise errors do not.
        self.a[0,2]+=.1
        r=p.section(self.a,self.z,0,2)
        self.assertAlmostEqual(r["domain"]["residual_kg"],0)
        self.assertFalse(r["checks"]["full_mass"])
        self.assertTrue(r["checks"]["partial_mass"])
        self.a[0,3]+=.12
        self.assertFalse(p.ready(p.section(self.a,self.z,0,2)))

    def test_lid_and_reverse_flow(self):
        self.a[0,15]-=1
        self.a[0,-1]+=1
        self.a[1,8]=.5
        r=p.section(self.a,self.z,0,1)
        self.assertTrue(r["checks"]["partial_mass"])
        self.assertFalse(r["checks"]["lid"])
        self.assertFalse(r["checks"]["reverse"])

    def test_shifted_time_and_inconsistent_step(self):
        with self.assertRaises(ValueError):p.section(self.a,self.z,0,.98)
        self.a[1,1]+=.001
        with self.assertRaises(ValueError):p.section(self.a,self.z,0,1)

    def test_profile_shape_can_fail_with_identical_height(self):
        # Preserve the first moment by moving equal mass from 80/160 to a 120/120 pair.
        a=dict(mean_height_m=120,below_lip=0.,plane_fraction=[.5,0,.5])
        b=dict(mean_height_m=120,below_lip=0.,plane_fraction=[0,1,0])
        delta=p.difference(a,b)
        self.assertTrue(delta["height_pass"])
        self.assertFalse(delta["profile_pass"])

if __name__=="__main__":unittest.main()
