import unittest

from rank import fit, np, R, H, T

class Spectrum(unittest.TestCase):
    def test_exact_changes(self):
        for temp in (250,600,1000,1200):
            j = np.flatnonzero(T==temp)[0]
            a = np.arange(12.)-5.5
            e = np.linspace(.1,.5,len(a))
            info,y,_ = fit(200+a,35+R[j]*a,e,e[::-1])
            self.assertEqual(info['cool'],temp)
            self.assertGreater(info['gain'],0)
            np.testing.assert_allclose(y,H[j]*a,atol=1.e-10)

    def test_hot(self):
        x = np.arange(12.)
        e = np.ones(12)
        info,_,_ = fit(x,x*R[-1],e,e)
        self.assertLess(info['gain'],0)

    def test_one_band(self):
        a = np.arange(12.)
        e = np.ones(12)
        for x,y in ((a,e),(e,a)):
            info,_,_ = fit(x,y,e,e)
            self.assertLess(info['gain'],0)

if __name__ == '__main__':
    unittest.main()
