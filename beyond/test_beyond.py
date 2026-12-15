"""Independent clock, geometry and synthetic recovery checks. No target spectra."""
import unittest
from types import SimpleNamespace
from align import np,sky,C,HI,LY,solve
from score import Spectrum,scale,normalize,early,late
from power import evaluate,response

class TestBeyond(unittest.TestCase):
    def test_collinear(self):
        xa=np.array([[20.,0.,0.]])
        xb=-2.*xa
        vb=np.array([[-30.,0.,0.]])
        test=solve(xa,xa,xb,vb)
        self.assertAlmostEqual(test['ssb_hz'][0],HI*np.sqrt((1.+30./C)/(1.-30./C)),places=5)
        self.assertAlmostEqual(test['lead_years'][0],80.*LY/(1.-30./C),places=9)
        self.assertEqual(test['miss_arcmin'][0],0.)

    def test_future(self):
        rng=np.random.default_rng(42)
        xa=rng.uniform(1.,100.,size=(700,3))
        xb=-xa+rng.normal(size=xa.shape)
        va,vb=rng.normal(size=(2,*xa.shape))*90.
        pred=solve(xa,va,xb,vb)
        # Check the future event by its two distances, independently of the iteration.
        xb2=xb+vb*pred['lead_years'][:,None]/(LY*C)
        norm=lambda p:np.linalg.norm(p,axis=1)
        np.testing.assert_allclose((norm(xb2-xa)-norm(xa)+norm(xb))*LY,pred['lead_years'],atol=1.e-10,rtol=0.)
        direct=-sky.unit(xa)
        rad=sky.unit(xb2-xa)
        nu=pred['ssb_hz']*(1.-sky.dot(va,direct)/C)
        rx=nu/(1.-sky.dot(va,rad)/C)*(1.-sky.dot(vb,rad)/C)/np.sqrt(1.-(norm(vb)/C)**2)
        np.testing.assert_allclose(rx,HI,atol=.00001,rtol=0.)

    def test_selection(self):
        rng=np.random.default_rng(531)
        r=SimpleNamespace(ssb_hz=HI,hip=1234,rv_err=.1)
        spectra=[Spectrum(normalize(rng.normal(size=(16,117000))),HI-164000.,2.8,
                        1.+(i*100.+np.arange(16)*1.3)/HI,18.) for i in range(6)]
        for s in spectra:np.testing.assert_allclose(response(s,HI)[1].sum(1),1.)
        rows=list(evaluate(r,spectra,n=2))
        self.assertTrue(any(x['passed'] and x['level']==4. for x in rows))
        self.assertFalse(early(np.array([5.,4.,5.,5.,0.,5.])))
        self.assertFalse(late(np.array([5.,0.,.5]),np.zeros((3,4095)))['passed_late'])

if __name__=='__main__':unittest.main()
