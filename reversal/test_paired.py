"""Synthetic counterexamples for separate medians and a joint shift test."""
import unittest
from score import np,Curve,summary,randomized,masks
from paired import paired,shifts

def data():
    visit=np.repeat(np.arange(12),20)
    phase=np.tile(np.arange(-10,10)*.05,12)
    return Curve(1234,phase,visit,.16,.50,.10,np.zeros((240,2)),np.full((240,2),.02))

class Tests(unittest.TestCase):
    def test_disjoint(self):
        s=data()
        mid=masks(s,s.phase)[0]
        s.flux[mid&(s.visit<6),0]=-.08
        s.flux[mid&(s.visit>=6),1]=.08
        self.assertTrue(summary(s)['gate'])
        self.assertFalse(paired(s)['same_scan'])
        self.assertEqual(paired(s)['visits'],0)

    def test_flat_second_band(self):
        s=data()
        s.flux[masks(s,s.phase)[0],0]=-.10
        result=shifts(s)
        self.assertEqual(result['p2'],1.)
        self.assertFalse(result['separate'])

    def test_both(self):
        s=data()
        s.flux[masks(s,s.phase)[0]]=[-.10,.10]
        self.assertTrue(paired(s)['same_scan'])
        result=shifts(s)
        self.assertTrue(result['separate'])
        self.assertEqual(randomized(s,summary(s)['score']),
                         (result['valid'],result['ties_or_stronger'],result['p']))

if __name__=='__main__':unittest.main()
