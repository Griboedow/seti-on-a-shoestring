"""Exact plateaux, a single long event, contaminated samples and a stronger burst."""
from search import Curve,np,blocks,verdict,process
from types import SimpleNamespace
import unittest

def sample():
    n=3000
    return Curve(1,.8,np.arange(n)/720.,np.ones((n,2))*[512.,680.],np.arange(n))

def pulse(s,i,n=4,amp=.1):
    s.f[i:i+n]*=(1.+amp*np.array([1.,s.crowd]))

class TestLevels(unittest.TestCase):
    def test_recovery(self):
        r=SimpleNamespace(tic=1,primary=True,level=.1)
        s=sample()
        v,_=process(r,[s])
        self.assertTrue(v['injected'] and v['located'] and v['recovered'])
        self.assertFalse(v['passed'])
        s=sample()
        pulse(s,90,amp=.2)
        v,_=process(r,[s])
        self.assertTrue(v['located'] and not v['recovered'])

    def test_time(self):
        s=sample()
        pulse(s,600,10)
        self.assertFalse(verdict(blocks(s,.1),.1)[2]['recurrent'])
        pulse(s,1700)
        self.assertTrue(verdict(blocks(s,.1),.1)[2]['passed'])
        s.f[1702]=np.nan
        self.assertFalse(verdict(blocks(s,.1),.1)[2]['passed'])

    def test_bands(self):
        s=sample()
        pulse(s,600)
        pulse(s,1800)
        s.f[1801,1]*=1.1
        self.assertFalse(verdict(blocks(s,.1),.1)[2]['passed'])
        s=sample()
        pulse(s,600)
        s.cad[602:]+=1
        self.assertFalse(verdict(blocks(s,.1),.1)[0])
if __name__=='__main__':unittest.main()
