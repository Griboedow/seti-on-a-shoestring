"""Synthetic recovery, independent crossing geometry and archive timing checks."""
import unittest
from predict import ROOT,pd,np,sky,observer,orbit
from detect import STEP,fit,pulse,verdict,control
from scipy.optimize import minimize_scalar

class Tests(unittest.TestCase):
    def test_positions(self):
        o=orbit()
        d=pd.read_csv(ROOT/'predictions.csv')
        for r in d.itertuples():
            n=sky(r.RA,r.Dec)
            def perpendicular(bjd):
                x=o(observer(o,bjd,n))
                return np.cross(n,x)
            ref=perpendicular(r.peak_time)
            def dist(dt):return np.linalg.norm(perpendicular(r.bjd+dt)-ref)
            opt=minimize_scalar(dist,bounds=(-.02,.02),method='bounded',options={'xatol':1.e-10})
            self.assertLess(abs(opt.x)*86400.,.02)
            self.assertAlmostEqual(dist(0.)/r.diameter_au,r.miss,places=6)
            for moment,width in [(r.peak_time,r.timescale),(r.bjd,r.minutes)]:
                delta=1./86400.
                v=np.linalg.norm(perpendicular(moment+delta)-perpendicular(moment-delta))/(2*delta)
                self.assertAlmostEqual(v*width/1440./r.diameter_au,1.,places=5)

    def test_exposure(self):
        for d in [.05,.20,.3333]:
            x=np.linspace(-2.,2.,32)
            offsets=np.linspace(-.5,.5,10001)*d
            mean=np.trapezoid(2.**(-4.*(x[:,None]+offsets)**2),offsets,axis=1)/d
            np.testing.assert_allclose(pulse(x,d),mean,atol=1.e-8)

    def test_lost_centre(self):
        t=np.arange(-80.,80.)*STEP
        t=t[abs(t)>3.*STEP]
        self.assertTrue(np.isnan(fit(t,np.ones((len(t),2)),np.array([0.]),4.*STEP,.8)).all())

    def test_amplitude(self):
        w=3.1*STEP
        t=(np.arange(-2000,2000)+.41)*STEP
        x=t/w
        y=np.column_stack([1.+.001*x+.0001*x*x,2.-.002*x+.0001*x*x])
        y+=pulse(x,STEP/w)[:,None]*[.05,.05*2.*.63]
        v=fit(t,y,np.array([0.]),w,.63)[0]
        np.testing.assert_allclose(v,.05,atol=1.e-12)
        dist=control(t,y,0.,w,.63)
        self.assertTrue(verdict(v,dist,.05)['passed'])
        self.assertFalse(verdict(-v,dist,.05)['passed'])
        self.assertFalse(verdict(v,dist,.2)['passed'])
        self.assertFalse(verdict(v,dist[:1000],.05)['passed'])

if __name__=='__main__':unittest.main()
