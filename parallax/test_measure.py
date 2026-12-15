"""Synthetic coverage, noise and conservative two-sided veto checks."""
from types import SimpleNamespace
import unittest
from measure import np,aperture,analyze,X,Y

class Exposure(unittest.TestCase):
    def setUp(self):
        time = 1500.+np.arange(-6,7)/48.
        self.r = SimpleNamespace(tdb=1500.,lo_sec=-18.,hi_sec=16.,forecast=10.)
        self.a = dict(start=time-1/96.,end=time+1/96.,time=time,quality=np.zeros(13),
                x=np.full(13,10.),y=np.full(13,10.),flux=np.full((13,21,21),200.),
                mask=np.zeros((13,21,21),bool),err=np.full((13,21,21),.1))

    def test_quiet(self):
        result = analyze(self.r,self.a)
        self.assertTrue(result['missing'])
        self.assertFalse(result['visible'])
        self.assertTrue(18<aperture(self.a,6,20)[0]<20)

    def test_visible(self):
        self.a['flux'][6,10,10]+=20
        info = analyze(self.r,self.a)
        self.assertTrue(info['visible'])
        self.assertFalse(info['missing'])
        self.a['flux'][7:,10,10]+=20
        info = analyze(self.r,self.a)
        self.assertFalse(info['visible'])
        self.assertFalse(info['missing'])

    def test_flags(self):
        self.a['quality'][6] = 4
        self.assertEqual(analyze(self.r,self.a)['reason'],'central mask')
        self.r.hi_sec = 910
        self.assertEqual(analyze(self.r,self.a)['reason'],'timing')

if __name__ == '__main__':
    unittest.main()
