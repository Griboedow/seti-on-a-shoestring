"""Check the pixel offsets, flanking baselines and injected signal flags."""
import unittest
import test_measure
from subtract import fit, aligned, np

class Subtraction(unittest.TestCase):
    def setUp(self):
        pair=test_measure.Exposure()
        pair.setUp()
        self.a,self.r=pair.a,pair.r
        self.a.update(x0=np.zeros(13),y0=np.zeros(13))

    def test_motion(self):
        a=self.a
        a['x0'][3]=1
        a['y0'][3]=-1
        a['flux'][3,11,9]+=7
        self.assertEqual(aligned(a,3,'flux')[10,10],207)
        self.assertTrue(aligned(a,3,'mask')[:,0].all())
        self.assertTrue(aligned(a,3,'mask')[-1,:].all())

    def test_flat(self):
        a,r=self.a,self.r
        a['flux'][6]-=100
        null=fit(a,r)
        self.assertTrue(null['testable'] and null['missing'] and null['recovered1'])
        self.assertAlmostEqual(null['low'],0.)
        a['flux'][6,10,10]+=20
        flash=fit(a,r)
        self.assertTrue(flash['bright'])
        self.assertFalse(flash['missing'] or flash['recovered1'])
        a['flux'][7:,10,10]+=20
        self.assertFalse(fit(a,r)['bright'])

    def test_star_dominated(self):
        # If only the star sets the image scale, a real flare can vanish.
        a,r=self.a,self.r
        y,x=np.indices((21,21))
        shape=np.exp(-((x-10.)**2+(y-10.)**2)/2.5)
        a['flux']+=100*shape
        a['flux'][6]+=5*shape
        self.assertAlmostEqual(fit(a,r)['low'],0.,places=7)
        self.assertTrue(fit(a,r,sky_only=True)['bright'])

    def test_invalid(self):
        a,r=self.a,self.r
        self.assertEqual(fit(a,r,1)['reason'],'timing')
        a['mask'][6,9,10]=True
        self.assertEqual(fit(a,r)['reason'],'central pixels')
        a['quality'][:3]=1
        a['mask'][:]=False
        self.assertEqual(fit(a,r)['reason'],'baseline')

if __name__=='__main__':
    unittest.main()
