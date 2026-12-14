import unittest
import numpy as np
from model import vertical_m,uniform,layered,stability

class TestMountain(unittest.TestCase):
    def test_cutoff(self):
        self.assertGreater(vertical_m(2*np.pi/20000,.012,15).real,0)
        self.assertGreater(vertical_m(2*np.pi/4000,.012,15).imag,0)
    def test_uniform_analytic(self):
        z=np.linspace(0,12000,241)
        for L in [4000.,20000.]:
            k=2*np.pi/L
            w,_=layered(z,k,lambda z:.012,15,50)
            np.testing.assert_allclose(w,uniform(z,k,.012,15,50),rtol=5e-7,atol=1e-9)
    def test_boundary_and_flux(self):
        z=np.linspace(0,12000,241); k=2*np.pi/15000
        w,d=layered(z,k,stability,15,50)
        self.assertAlmostEqual(w[0],1j*k*15*50)
        flux=np.imag(np.conj(w)*d)
        self.assertLess(np.max(np.abs(flux-flux[0]))/max(np.abs(flux)),5e-7)
    def test_hydrostatic_long_wave_limit(self):
        k=2*np.pi/1e6
        self.assertLess(abs(vertical_m(k,.012,15)-vertical_m(k,.012,15,True)),1e-7)

if __name__=="__main__": unittest.main()
