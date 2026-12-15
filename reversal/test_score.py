"""Directional and cadence checks using artificial per-scan measurements."""
import unittest
from score import np,Curve,summary,randomized,masks

def fake():
    visits=np.repeat(np.arange(14),23)
    phi=np.tile(np.linspace(-.20,.20,23),14)
    s=Curve(1234,phi,visits,.16,.50,.10,np.zeros((len(phi),2)),np.full((len(phi),2),.02))
    mid,_,_=masks(s,s.phase)
    s.flux[mid]=[-.10,.07]
    return s

class TestContrast(unittest.TestCase):
    def test_sign(self):
        s=fake()
        self.assertAlmostEqual(summary(s)['weakest'],.07)
        self.assertTrue(summary(s)['gate'])
        s.flux*=-1
        self.assertLess(summary(s)['score'],0.)
    def test_one_side(self):
        s=fake()
        s.flux[masks(s,s.phase)[1],1]=.09
        self.assertFalse(summary(s)['gate'])
    def test_dependence(self):
        s=fake()
        s.visit%=2
        self.assertFalse(summary(s)['eligible'])
    def test_secondary(self):
        s=fake()
        s.secondary=.01
        self.assertFalse(summary(s)['eligible'])
    def test_null(self):
        s=fake()
        n,k,p=randomized(s,summary(s)['score'])
        self.assertGreater(n,1024)
        self.assertLess(12*p,.05)
if __name__=='__main__':unittest.main()
