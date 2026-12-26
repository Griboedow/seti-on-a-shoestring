"""Numerical, analytic and table consistency checks on the camera simulation."""
import numpy as np
import pandas as pd
from boundary import loss,PULSES
from response import ROOT,coadd,SKY


def verify():
    rng = np.random.default_rng(551)
    charges = rng.uniform(300,1200,(128,2,10,9))
    fast,contrast = np.moveaxis(coadd(charges,1500.),-1,0)
    clipped = np.sort(charges,axis=-2)[:,:,1:9].sum(axis=(-1,-2))
    np.testing.assert_allclose(fast+contrast,(clipped/16-9*SKY)/1500.)
    for width,eq,slope in PULSES:
        frac = loss(rng.uniform(0.,20.,10000),width,eq,slope)
        assert np.all((frac>=0.)&(frac<=1.))
        np.testing.assert_allclose(frac.sum(axis=(1,2))*2,eq,atol=1.e-10)
    # A pulse entirely inside the fast group.
    x = (np.arange(10000)+.5)/10000
    f = loss(2*x,2.,2.,False)[:,0]
    ratio = 1.-1.25*(f.sum(1)-f.max(1))/f.sum(1)
    np.testing.assert_allclose(ratio,1-1.25*np.minimum(x,1.-x))
    assert np.mean(ratio>=.65)==.56
    # Longer rectangular pulse crossing a 20 s boundary, a >= b.
    a = 2.+2*x
    v = loss(20.-a,4.,2.,False)
    clipped = v.sum((1,2))-v.max(2).sum(1)
    ratio = (v.sum((1,2))-1.25*clipped)/v[:,0].sum(1)
    np.testing.assert_allclose(ratio,6.5/a-1.25)
    assert np.all((4-a[ratio>=.65])/a[ratio>=.65]>.169)
    f = pd.read_csv(ROOT/'response.csv')
    g = pd.read_csv(ROOT/'boundary.csv')
    assert (f.trials==f.cross20+f.cross120+f.within).all()
    assert (f.hits==f.cross20_hits+f.cross120_hits+f.within_hits).all()
    assert (f.fast>=f.hits).all() and (2*f.repeated<=f.hits).all()
    assert (g.after==g.cross20+g.cross120+g.within).all()
    assert (g.after<=g.before).all() and (g.before<=g.trials).all()
    np.testing.assert_allclose(g.after/g.before,g.retained,equal_nan=True)
    primary = g[(g.rate==20000)&(g.crowd==1)&(g.jitter==.005)&(g.slope==0)&(g.equiv==2)]
    assert primary[primary.width==2].retained.item()>=.9
    assert primary[primary.width==4].retained.item()<=.1
    print('Checked clipped counts, fluence, noiseless ratios, boundary partitions and paired predictions.')


if __name__=='__main__':
    verify()
