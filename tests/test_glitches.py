# SPDX-License-Identifier: GPL-3.0-only
"""Shapes, units and labels of deterministic glitches."""
import unittest

import numpy as np
from gw_constants import C_M_S

from lisa_noise.carrier_topology import CARRIER_PRIMITIVES,MOSAS
from lisa_noise.glitches import READOUTS,Glitch,laser_glitch,mass_glitch,pulse,readout_glitch,step
from lisa_noise.sideband_topology import SIDEBAND_PRIMITIVES

TIME=dict(onset_s=50.,rise_s=3.,decay_s=40.)


class GlitchTests(unittest.TestCase):
    def test_pulse_and_step(self):
        t=np.linspace(0.,2000.,200_001);dt=t[1]
        for a,b in ((3.,40.),(40.,3.),(10.,10.),(10.,10.+1e-9)):
            p=pulse(t,a,b)
            running=np.concatenate(([0.],np.cumsum((p[1:]+p[:-1])*dt/2)))
            np.testing.assert_allclose(step(t,a,b),running,atol=1e-6)
            self.assertAlmostEqual(step(1e6,a,b),1.,delta=1e-12)
            self.assertTrue(np.all(p>=0))
        literal=(np.exp(-t/40.)-np.exp(-t/3.))/37.
        np.testing.assert_allclose(pulse(t,3.,40.),literal,rtol=1e-11,atol=1e-17)
        np.testing.assert_allclose(pulse(t,10.,10.),t*np.exp(-t/10.)/100.,rtol=1e-12)
        self.assertTrue(np.all(pulse(np.array([-5.,-1e-9,0.]),3.,40.)==0))
        self.assertTrue(np.all(step(np.array([-5.,-1e-9,0.]),3.,40.)==0))

    def test_physical_units(self):
        t=np.linspace(0.,3000.,300_001);dt=t[1]
        mass=mass_glitch("12",velocity_change_m_s=2e-12,**TIME)
        self.assertEqual(mass.primitive,"tm_12")
        self.assertAlmostEqual(mass(3000.)*C_M_S/2e-12,1.,delta=1e-12)
        readout=readout_glitch("sci","31",displacement_m=5e-12,**TIME)
        self.assertEqual(readout.primitive,"oms_sci_31")
        self.assertAlmostEqual(np.sum(readout(t))*dt*C_M_S/5e-12,1.,delta=1e-6)
        laser=laser_glitch("23",frequency_step_hz=1e3,carrier_hz=2.8e14,**TIME)
        self.assertAlmostEqual(laser(3000.)*2.8e14/1e3,1.,delta=1e-12)
        for glitch in (mass,readout,laser):
            self.assertTrue(np.all(glitch(t[t<=50.])==0))

    def test_labels_belong_to_the_graph(self):
        for m in MOSAS:
            self.assertIn(mass_glitch(m,velocity_change_m_s=1.,**TIME).primitive,CARRIER_PRIMITIVES)
            self.assertIn(laser_glitch(m,frequency_step_hz=1.,carrier_hz=1.,**TIME).primitive,CARRIER_PRIMITIVES)
            for k in READOUTS:
                self.assertIn(readout_glitch(k,m,displacement_m=1.,**TIME).primitive,SIDEBAND_PRIMITIVES)

    def test_invalid_input(self):
        good=("tm_12",0.,1.,2.,1.,True)
        for i,bad in ((0,"tm_11"),(0,None),(1,np.nan),(2,0.),(3,-1.),(4,np.inf),(5,1)):
            with self.assertRaises(ValueError):Glitch(*good[:i],bad,*good[i+1:])
        with self.assertRaises(ValueError):mass_glitch("44",velocity_change_m_s=1.,**TIME)
        with self.assertRaises(ValueError):readout_glitch("isi","12",displacement_m=1.,**TIME)
        with self.assertRaises(ValueError):laser_glitch("12",frequency_step_hz=1.,carrier_hz=0.,**TIME)


if __name__=="__main__":
    unittest.main()
