"""Small offline checks using a constructed crossing and synthetic flux."""
import unittest
from score import np,point,offsets,displaced,compare,interp,rank_null,GRID,DISC
import intersect as geo

class TestPaths(unittest.TestCase):
    def test_intersection(self):
        o=geo.orbit()
        t=1695.5
        s=t+geo.YEAR*3+.37
        n=o(s)-o(t)
        n=n/np.linalg.norm(n)
        _,a,b=geo.cross(o,n[None,:],np.linspace(t-2.021,t+2.01,32),geo.YEAR*3)
        self.assertLess(float(np.min(np.maximum(abs(a-t),abs(b-s))))*86400.,.001)

    def test_offset(self):
        rng=np.random.default_rng(42)
        t=np.arange(-9000.5,9000.,2.)
        a=t,rng.normal(size=(2,len(t)))+500.,1.
        b=t+400.,a[1],1.
        self.assertTrue(np.allclose(displaced(a,b,np.array([400.])),1.))
        random=offsets(7,b)
        self.assertTrue((abs(random)>360).all() and len(set(random))==4095)
        self.assertTrue(np.allclose(displaced(a,b,random[:4]),
            [np.min(compare(interp(a,GRID),interp(b,GRID,s))[1]) for s in random[:4]]))
        self.assertGreater(point(a,a,GRID)['score'],.9999)
        self.assertLess(point(a,(t,-a[1],1.),GRID)['score'],-.9999)

    def test_gap(self):
        t=np.arange(-180.25,180.,2.)
        a=t,np.array([np.sin(t),np.cos(t)]),1.
        keep=t<40.
        b=t[keep],a[1][:,keep],1.
        self.assertTrue(np.isnan(point(a,b,GRID)['score']))
        self.assertGreater(point(a,b,DISC)['score'],.9999)
        self.assertTrue(np.isnan(rank_null(.6,np.zeros(1023))['adjusted']))
        self.assertEqual(rank_null(.6,np.array([.6]*1024))['adjusted'],1.)

if __name__=='__main__':unittest.main()
