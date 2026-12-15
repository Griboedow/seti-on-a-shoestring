"""Reference orientations, recovery and a scan alias."""
import unittest
from types import SimpleNamespace
import numpy as np
from forecast import project,residual,visits,solar

def orbit(e=0.,node=0.,inc=0.):
    return SimpleNamespace(ra=41.,dec=39.,semi_major_axis=20.,eccentricity=e,
        pos_ascending_node=node,arg_periastron=0.,inclination=inc,period=724.,t_periastron=0.)

class Tests(unittest.TestCase):
    def test_nodes(self):
        for e in [0.,.66,.849]:
            r=orbit(e,node=90.)
            t=r.period*np.array([0.,.5,1.])
            np.testing.assert_allclose(project(r,t),[[20*(1-e),0.],[-20*(1+e),0.],
                                                       [20*(1-e),0.]],atol=1.e-10)
    def test_quarter(self):
        for angle in [0.,90.,180.]:
            r=orbit(inc=angle)
            t=r.period*np.array([0.,.25])
            np.testing.assert_allclose(project(r,t),[[0.,20.],[20*np.cos(np.deg2rad(angle)),0.]],
                                       atol=1.e-10)
    def test_reversed(self):
        r=orbit(.4)
        t,d=visits(r,solar())
        self.assertIn(len(t),[21,22])
        self.assertTrue((abs(d[1:]-d[:-1])==2).all())
        v=project(r,t-t.mean())
        z=-v+np.column_stack([d+.2*t,10*d-.07*t])
        np.testing.assert_allclose(residual(t,d,z),-residual(t,d,v),atol=1.e-8)
    def test_year(self):
        r=orbit()
        r.period=365.25
        t=np.arange(20)*.5*r.period
        bias=(-1.)**np.arange(20)
        np.testing.assert_allclose(residual(t,bias,project(r,t)),0.,atol=1.e-10)

if __name__=='__main__':unittest.main()
