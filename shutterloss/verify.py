"""Check centering, rejected adjacent dips, common-time veto and depth transfer."""
import numpy as np
import pandas as pd
from acquire import ROOT
from contrast import groups,detect,coincidence
from decisions import predict,check


def verify():
    cd = np.arange(600,1200)
    fast = dict(c=cd,good=np.ones(len(cd),bool),raw_time=cd*20/86400)
    slow = dict(c=cd[::6]//6,good=np.ones(100,bool),raw_time=(cd[::6]*20+50)/86400)
    ix,js,m,n = groups(fast,slow)
    assert len(ix)==92 and m==n==100 and np.array_equal(js[50],np.arange(300,306))
    fast['good'][301] = False
    assert len(groups(fast,slow)[0])==83
    fast['raw_time'][200]+=.15/86400
    assert groups(fast,slow)[-1]==98
    r = dict(sd=.001,sp=.001,sl=.001)
    a = dict(c=cd[:3],d=np.zeros(3),p=np.zeros(3),l=np.zeros(3),aux=np.array([0,8,0]),
             neighbor=np.array([[0,0],[0,0],[0,.01]]))
    ix = np.arange(3)
    assert detect(r,a,ix,added=.02)['ok'].tolist()==[True,False,False]
    assert not detect(r,a,ix,added=.02,through=1)['ok'].any()
    assert not detect(r,a,ix,added=.02,through=.5)['ok'].any()
    cov,veto = coincidence(a,ix,[(cd, np.array([599,603]))])
    assert np.all(cov==1) and veto.tolist()==[True,False,True]
    e = dict(tic=22,sign=1,sector=1,cadence=33,time=1,camera=1,ccd=2,x=3,y=4,depth=.03,
             loss=.03,score=17,crowd=.76,survives=1)
    early = predict(pd.DataFrame([e,dict(e,score=19,crowd=.4),dict(e,score=19,survives=0)]))
    late = pd.DataFrame([dict(e,sector=3,cadence=101,depth=.035,camera=2),
                         dict(e,sector=3,cadence=102,depth=.04,camera=2)])
    assert len(early)==1 and check(early,late).late.tolist()==[101]
    for stage in ('pilot','early','late'):
        file = ROOT/f'{stage}_coverage.csv'
        if file.exists():
            s = pd.read_csv(file).query("status == 'ok'")
            assert (s.n==6*s.groups).all() and (s.aligned<=s.complete).all()
            e = pd.read_csv(ROOT/f'{stage}_events.csv')
            assert len(e)==s.dip_loss.sum()+s.peak_loss.sum()
    print('Checked group timing, gaps, boundaries, rejection controls and available tables.')


if __name__=='__main__':
    verify()
