"""Run with python -m unittest test_pairs from this directory."""
import unittest
from pairs import np,delay,combine,measure,STARS,histogram,BINS,probability


def series(us,pis=None,dets=None,groups=None):
    n=len(us)
    return dict(t=np.array(us,dtype=float)*1.e-6,
        pi=np.array(pis if pis is not None else ([115,114]*n)[:n]),
        det=np.array(dets if dets is not None else ([3,60]*n)[:n]),
        gti=np.array(groups if groups is not None else [1]*n))


class TestPairing(unittest.TestCase):
    def test_limit_and_sign(self):
        for lag,code in [(31,None),(32,0),(39,0),(41,1),(4127,511),(4129,None)]:
            for first in [True,False]:
                s=series([0,lag],pis=[115,35] if first else [35,115])
                c,unit,i=delay(**s)
                self.assertEqual(list(c),[] if code is None else [code+512*(not first)])
                if len(c):self.assertEqual(unit[0],6)
    def test_neighbors(self):
        # The central pair has two more-distant neighbours.
        s=series([1,100,150,230])
        self.assertEqual(list(delay(**s)[2]),[1])
        for s in [series([0,100],dets=[11,17]),series([0,100],pis=[115,116]),
                  series([0,100],groups=[0,1]),series([0,100,101]),
                  series([0,64,128]),series([0,0,100])]:
            self.assertEqual(len(delay(**s)[0]),0)
        # A nearby photon in another GTI cannot veto this pair.
        self.assertEqual(list(delay(**series([0,100,101],groups=[0,0,1]))[2]),[0])
    def test_units_and_rank(self):
        raw=[histogram(series([0,35,10000,10035],dets=d))
             for d in [[1,60,60,2],[2,50,53,0]]]
        h,v,u=combine(*(np.array(row) for row in zip(*raw)))
        self.assertEqual((h[0],v[0],u[0]),(4,2,2))
        self.assertEqual(probability(h)[1][0],64.**-4)
        src=STARS.index[0]
        meta=dict(usable=2,scheduled=4,events=8)
        m=measure(src,h,v,u,meta)
        self.assertTrue(m['eligible'])
        self.assertEqual(m['code'],0)
        for z in [v,u]:
            z[0]=1
            self.assertFalse(measure(src,h,v,u,meta)['eligible'])
            z[0]=2
        meta['scheduled']=5
        self.assertFalse(measure(src,h,v,u,meta)['eligible'])
    def test_tie(self):
        h=np.zeros(BINS,int)
        for j in [5,514,2]:h[j]=4
        h[512+5]=4
        x=measure(STARS.index[0],h,h,h,dict(usable=3,scheduled=4,events=32))
        self.assertEqual(x['code'],2)
    def test_reverse(self):
        rng=np.random.default_rng(59)
        s=series(np.cumsum(rng.integers(16,4410,10001))+.13)
        s['t']+=1.2e8
        c,units,_=delay(**s)
        r={k:v[::-1] for k,v in s.items()}
        r['t']=-r['t']
        d,b,_=delay(**r)
        np.testing.assert_array_equal(d[::-1],c^512)
        np.testing.assert_array_equal(b[::-1],units)


if __name__=='__main__':unittest.main()
