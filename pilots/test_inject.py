"""Cross-check local additions against exact full-array merging."""
from inject import np,change,merge,read,insert,key,histogram,BINS,sys
import unittest


def check(old,rng,reps):
    h=np.bincount(key(old),minlength=49*BINS)
    n=0
    for _ in range(reps):
        count=int(rng.integers(1,65))
        code=int(rng.integers(0,BINS))
        nw=insert(old,code,rng.random(count),rng.random((count,2)),0.)
        if nw is None:continue
        one=change(old,nw,h)
        two=histogram(merge(old,nw))
        for x,y in zip(one,two):np.testing.assert_array_equal(x,y)
        n+=1
    return n


class CheckUpdate(unittest.TestCase):
    def test_overlap(self):
        rng=np.random.default_rng(1168)
        for rate in [1.,50.,500.,10000.]:
            n=int(rate*2)+7
            t=np.round(rng.random(n)*2.,5)
            t.sort()
            s=dict(t=t,gti=(t>=1).astype(int),lo=np.array([0.,1.]),hi=np.array([1.,2.]),
                pi=rng.integers(35,400,n),det=rng.integers(0,7,n)*10)
            self.assertGreater(check(s,rng,40),35)

    def test_edges(self):
        old=dict(t=np.arange(20)*.001,gti=np.zeros(20,int),pi=np.tile([85,170],10),
                 det=np.tile([15,20],10))
        h=np.bincount(key(old),minlength=BINS*49)
        for j in [0,1,3,7,10,19]:
            nw={k:v[[j,j]] for k,v in old.items()}
            a=change(old,nw,h);b=histogram(merge(old,nw))
            for v,w in zip(a,b):np.testing.assert_array_equal(v,w)


if __name__=='__main__':
    if '--archive' in sys.argv:
        rng=np.random.default_rng(779)
        for obs in ['1114010101','1114010102','1100380101','1114010119']:
            print(obs,check(read(obs),rng,25),flush=True)
    else:unittest.main()
