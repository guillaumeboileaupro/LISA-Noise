# SPDX-License-Identifier: GPL-3.0-only
import os
import unittest

import numpy as np

from lisa_noise.carrier_topology import (MOSAS,CARRIER_LABELS,CARRIER_PRIMITIVES,
    carrier_terms,compose_carriers,project_carrier_factors)

try:
    import lisa_noise_native
except ImportError:
    lisa_noise_native=None


OPTIONS=dict(primitive_labels=CARRIER_PRIMITIVES,incoming_mosas=MOSAS,max_working_bytes=8_000_000)


def reference_matrices(gains,optical):
    """Independent receptor-first equations, expressed using names."""
    a=np.zeros((18,39));b=np.zeros((18,6))
    for lab in MOSAS:
        host,remote=lab
        adj=host+next(s for s in "123" if s not in lab)
        for family in ("sci","ref","tmi"):
            row=CARRIER_LABELS.index(f"{family}_{lab}")
            def term(name,coeff):
                a[row,CARRIER_PRIMITIVES.index(name)]+=coeff
            term(f"laser_{lab}",-1.)
            term(f"oms_{family}_{lab}",1.)
            term(f"clock_{host}",-gains[row])
            if family=="sci":
                b[row,MOSAS.index(lab)]=1.
            else:
                term(f"laser_{adj}",1.)
                term(f"backlink_{lab}",1.)
                if family=="tmi":
                    term(f"tm_{lab}",-2.*optical[MOSAS.index(lab)])
    return a,b


class SplitCarrierTests(unittest.TestCase):
    def setUp(self):
        if lisa_noise_native is None:
            if os.environ.get("LISA_NOISE_REQUIRE_NATIVE")=="1":
                self.fail("native split carrier extension required")
            self.skipTest("native split carrier extension not installed")

    def test_graph_and_variable_calibration(self):
        rng=np.random.default_rng(16)
        local=rng.standard_normal((17,39))*1e-14
        incoming=rng.standard_normal((17,6))*1e-14
        gains=rng.uniform(-1e-6,1e-6,(17,18))
        optical=rng.uniform(.9,1.1,(17,6))  # deliberately exaggerated calibration control
        actual=compose_carriers(local,incoming,gains,optical,**OPTIONS)
        expected=[]
        for x,y,g,o in zip(local,incoming,gains,optical):
            a,b=reference_matrices(g,o)
            expected.append(a@x+b@y)
        err=float(np.max(abs(actual-np.asarray(expected)))/1e-14)
        self.assertLess(err,4e-15)
        self.assertFalse(actual.flags.writeable)
        # Compare exported term meaning, including the receiver/remote distinction.
        a,b=reference_matrices(gains[0],optical[0])
        aa=np.zeros_like(a);bb=np.zeros_like(b)
        for row,primitive,reception,coefficient in carrier_terms(gains[0],optical[0]):
            if reception is None:
                aa[row,primitive]+=coefficient
            else:
                self.assertEqual(CARRIER_PRIMITIVES[primitive],f"laser_{MOSAS[reception][::-1]}")
                bb[row,reception]+=coefficient
        np.testing.assert_array_equal(aa,a);np.testing.assert_array_equal(bb,b)
        print(f"carrier sample normalized max error={err:.3e}, terms={len(carrier_terms(gains[0],optical[0]))}")

    def test_complex_cross_spectra_and_reduced_limit(self):
        rng=np.random.default_rng(17)
        f=np.linspace(.001,.08,41);rank=7
        local=(rng.standard_normal((len(f),39,rank))+1j*rng.standard_normal((len(f),39,rank)))*1e-20
        # Six directed unequal light times, supplied by the geometry caller.
        tau=np.array([8.1,8.5,8.2,8.6,8.3,8.7])
        delay=np.exp(-2j*np.pi*f[:,None]*tau)
        remote_indices=[MOSAS.index(m[::-1]) for m in MOSAS]
        incoming=local[:,remote_indices]*delay[:,:,None]
        gains=np.linspace(-4e-7,4e-7,18)
        optical=np.linspace(.95,1.05,6)
        actual=project_carrier_factors(local,incoming,gains,optical,**OPTIONS,max_terms=1000000)
        a,b=reference_matrices(gains,optical)
        ref=np.einsum("ab,fbk->fak",a,local)+np.einsum("ab,fbk->fak",b,incoming)
        # Compare full complex CSD including non-identical correlated drivers.
        csd=actual@actual.conj().transpose(0,2,1)
        expected=ref@ref.conj().transpose(0,2,1)
        diag=np.sqrt(np.diagonal(expected,axis1=1,axis2=2).real)
        err=float(np.max(abs(csd-expected)/diag[:,:,None]/diag[:,None,:]))
        self.assertLess(err,2e-15)
        self.assertGreater(np.max(abs(csd.imag)),1e-40)
        self.assertFalse(actual.flags.writeable)
        # With laser, backlink, REF/TMI OMS and clocks disabled, xi is
        # exactly the previous reduced OMS_i + TM_i + D_i TM_reverse(i).
        # Mapping from sender-first link ij to DDPC MOSA ji is explicit.
        reduced=np.zeros_like(local);reduced[:,6:12]=local[:,6:12];reduced[:,18:24]=local[:,18:24]
        y=project_carrier_factors(reduced,np.zeros_like(incoming),np.zeros(18),np.ones(6),**OPTIONS,max_terms=1000000)
        difference=y[:,12:]-y[:,6:12]
        xi=y[:,:6]-.5*difference-.5*delay[:,:,None]*difference[:,remote_indices]
        old=reduced[:,18:24]+reduced[:,6:12]+delay[:,:,None]*reduced[:,6:12][:,remote_indices]
        np.testing.assert_allclose(xi/1e-20,old/1e-20,rtol=3e-15,atol=3e-15)
        print(f"carrier full complex CSD scaled error={err:.3e}, reduced limit max error="
              f"{np.max(abs(xi-old))/1e-20:.3e}")

    def test_invalid_inputs_and_budgets(self):
        x=np.zeros((2,39));y=np.zeros((2,6));g=np.zeros((2,18))
        with self.assertRaises(ValueError):compose_carriers(x,y,g,np.ones((2,6)),**(OPTIONS|dict(incoming_mosas=MOSAS[::-1])))
        with self.assertRaises(ValueError):compose_carriers(x,y,g+np.nan,np.ones((2,6)),**OPTIONS)
        with self.assertRaises(ValueError):compose_carriers(x,y,g,np.zeros((2,6)),**OPTIONS)
        with self.assertRaises(MemoryError):compose_carriers(x,y,g,np.ones((2,6)),**(OPTIONS|dict(max_working_bytes=1)))
        x=x[:,:,None].astype(complex);y=y[:,:,None].astype(complex)
        with self.assertRaises(ValueError):
            project_carrier_factors(x,y,np.zeros(18),np.ones(6),**OPTIONS,max_terms=1)
        with self.assertRaises(ValueError):
            project_carrier_factors(x[:,:,:0],y[:,:,:0],np.zeros(18),np.ones(6),**OPTIONS,max_terms=1000000)
        with self.assertRaises(MemoryError):
            project_carrier_factors(x,y,np.zeros(18),np.ones(6),**(OPTIONS|dict(max_working_bytes=1)),max_terms=1000000)
        with self.assertRaises(ValueError):
            project_carrier_factors(x+np.nan,y,np.zeros(18),np.ones(6),**OPTIONS,max_terms=1000000)
        with self.assertRaises(ValueError):
            lisa_noise_native.project_carrier_factors(x.tobytes()[:-1],y.tobytes(),2,1,[0.]*18,[1.]*6,8000000,1000000)


if __name__=="__main__":
    unittest.main()
