# SPDX-License-Identifier: GPL-3.0-only
import os
import unittest

import numpy as np

from lisa_noise.carrier_topology import MOSAS,carrier_terms
from lisa_noise.sideband_topology import SIDEBAND_MEASUREMENTS as Y,SIDEBAND_PRIMITIVES as P,sideband_terms

try:
    import lisa_noise_native
except ImportError:
    lisa_noise_native=None


class SidebandTests(unittest.TestCase):
    def setUp(self):
        if lisa_noise_native is None:
            if os.environ.get("LISA_NOISE_REQUIRE_NATIVE")=="1":
                self.fail("native sideband extension required")
            self.skipTest("native sideband extension not installed")
        rng=np.random.default_rng(31)
        self.gains=rng.uniform(-.3,.3,30)
        self.optical=rng.uniform(.8,1.2,6)
        self.m=rng.uniform(.2,.9,6)

    def matrices(self):
        local=np.zeros((30,57));remote=np.zeros((30,57))
        for row,primitive,reception,c in sideband_terms(self.gains,self.optical,self.m):
            if reception is None:
                local[row,primitive]+=c
            else:
                self.assertEqual(Y[row][-2:],MOSAS[reception])
                remote[row,primitive]+=c
        return local,remote

    def test_named_equations(self):
        local,remote=self.matrices()
        a=np.zeros((12,57));b=np.zeros((12,57))
        def beam(target,row,mosa,sign):
            m=self.m[MOSAS.index(mosa)]
            target[row,P.index(f"laser_{mosa}")]+=sign
            target[row,P.index(f"clock_{mosa[0]}")]+=sign*m
            target[row,P.index(f"modulation_{mosa}")]+=sign*m
        for n,mosa in enumerate(MOSAS):
            adjacent=mosa[0]+next(s for s in "123" if s not in mosa)
            beam(b,n,mosa[::-1],1.);beam(a,n,mosa,-1.)
            beam(a,6+n,adjacent,1.);beam(a,6+n,mosa,-1.)
            a[n,P.index(f"oms_sci_sb_{mosa}")]+=1
            a[6+n,P.index(f"oms_ref_sb_{mosa}")]+=1
            a[6+n,P.index(f"backlink_{mosa}")]+=1
            for row in (n,6+n):
                a[row,P.index(f"clock_{mosa[0]}")]-=self.gains[18+row]
        np.testing.assert_allclose(local[18:],a,atol=1e-15,rtol=0)
        np.testing.assert_allclose(remote[18:],b,atol=1e-15,rtol=0)
        carriers=carrier_terms(self.gains[:18],self.optical)
        self.assertEqual(sideband_terms(self.gains,self.optical,self.m)[:len(carriers)],carriers)

    def test_differential_clock_observable(self):
        # Consistent beatnotes on static arms: sideband minus carrier holds no
        # laser or backlink, and exactly m_remote (q_remote - q_local).
        offsets=np.arange(6)*.01
        reverse=[MOSAS.index(x[::-1]) for x in MOSAS]
        adjacent=[MOSAS.index(x[0]+next(s for s in "123" if s not in x)) for x in MOSAS]
        self.gains[:6]=offsets[reverse]-offsets
        self.gains[6:12]=offsets[adjacent]-offsets
        self.gains[18:24]=self.gains[:6]+self.m[reverse]-self.m
        self.gains[24:30]=self.gains[6:12]+self.m[adjacent]-self.m
        local,remote=self.matrices()
        for n,mosa in enumerate(MOSAS):
            d,e=local[18+n]-local[n],remote[18+n]-remote[n]
            mr=self.m[reverse[n]]
            clock=np.zeros(3);clock[int(mosa[0])-1]=-mr
            np.testing.assert_allclose(d[36:39],clock,atol=1e-15)
            clock=np.zeros(3);clock[int(mosa[1])-1]=mr
            np.testing.assert_allclose(e[36:39],clock,atol=1e-15)
            self.assertTrue(np.all(d[:18]==0) and np.all(e[:18]==0))
            np.testing.assert_allclose((local[24+n]-local[6+n])[36:39],0,atol=1e-15)

    def test_invalid(self):
        for args in ((self.gains[:29],self.optical,self.m),(self.gains,self.optical,0*self.m),
                     (self.gains*np.nan,self.optical,self.m),(self.gains,-self.optical,self.m),
                     (self.gains,self.optical,self.m*1j)):
            with self.assertRaises(ValueError):sideband_terms(*args)


if __name__=="__main__":
    unittest.main()
