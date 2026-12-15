"""Artificial binary tests. No archive target data are read."""
import unittest
from types import SimpleNamespace
import numpy as np
from eclipse import STEP,sep,Orbit,wrap,overlap
from edges import edges,learn,validate,grid

def signal(t,o,j,w,amp):
    y=np.zeros_like(t)
    for k,d in [(j,w),(1-j,2*o.s-w)]:
        dt=abs(wrap((t-o.centre(k))/o.p))*o.p
        y-=amp*np.clip((o.half(d)-dt)/STEP+.5,0.,1.)
    return y

def example(amp,seed=961):
    rng=np.random.default_rng(seed)
    t=3352.+(np.arange(11000)+.371)*STEP
    mid=.5*(t[0]+t[-1])
    o=Orbit(2.410031,mid-.774,mid-.774+2.410031*.5,.087,.313,.53)
    x=SimpleNamespace(tic=1,sector=0,Per=2.41,rsum=.316,i=np.rad2deg(np.arccos(o.b)))
    y=np.ones_like(t)
    for j,d in enumerate([.19,.084]):
        dt=wrap((t-o.centre(j))/o.p)*o.p
        z=sep(dt,o.p,o.b)/o.s
        y-=d*overlap(z,o.k)*(1.-.30*z*z)*(abs(dt)<.25*o.p)
    w=2.*o.s/(1.+o.k)
    y+=signal(t,o,1,w,amp)+rng.normal(0.,.0004,len(t))
    return t,y,x,mid,o,w

class Edges(unittest.TestCase):
    def test_geometry(self):
        _,_,_,_,o,_=example(0)
        a,b=grid(o)
        self.assertGreater(len(a),10)
        np.testing.assert_allclose(sep(a,o.p,o.b)+sep(b,o.p,o.b),2.*o.s,atol=1.e-14)
        self.assertTrue((abs(a-o.half())/STEP>=7.999).all())
        self.assertTrue((b/STEP>=8).all())

    def test_baseline(self):
        t,y,x,mid,o,w=example(0)
        f=(t-mid)**3*.0001+2.
        a,e,n=edges(t,f,o,0,[o.half(w)],.001)
        self.assertGreaterEqual(n.min(),8)
        np.testing.assert_allclose(a,0.,atol=1.e-12)

    def test_edges(self):
        t,y,x,mid,o,w=example(0)
        for j in [0,1]:
            f=signal(t,o,j,w,.01)
            for k,d in [(j,w),(1-j,2*o.s-w)]:
                a,e,n=edges(t,f,o,k,[o.half(d)],.001)
                np.testing.assert_allclose(a,.01,atol=1.e-10)

    def test_recover(self):
        t,y,x,mid,o,w=example(.004)
        a=t<mid
        r=SimpleNamespace(**learn(t[a],y[a],x,mid))
        self.assertEqual(r.status,'ok')
        self.assertEqual(r.j,1)
        self.assertLess(abs(r.wide-o.half(w)),.65*STEP)
        self.assertLess(abs(r.narrow-o.half(2*o.s-w)),.90*STEP)
        self.assertTrue(r.gate)
        self.assertTrue(validate(t[~a],y[~a],r)['passed'])

    def test_absence(self):
        t,y,x,mid,o,w=example(0)
        a=t<mid
        r=SimpleNamespace(**learn(t[a],y[a],x,mid))
        self.assertEqual(r.status,'ok')
        self.assertFalse(validate(t[~a],y[~a],r)['passed'])

if __name__=='__main__':unittest.main()
