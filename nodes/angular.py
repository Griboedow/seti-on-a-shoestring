"""Integrate the direct and four-time responses over all unknown node angles."""
import numpy as np
import pandas as pd
from response import CAT, PRED, Response, THETA, write
from support import track, beam
from dynamics import rotate


def intervals(a,b,ra,rb,r):
    """Piecewise constant response to rotating b about our line of sight."""
    x,y,z = np.moveaxis(a,-1,0).reshape(3,-1)
    u,v,w = np.moveaxis(b,-1,0).reshape(3,-1)
    p,q = np.hypot(x,y),np.hypot(u,v)
    outer = (w-z)*np.tan(THETA)
    valid = (p>1+ra)&(q>1+rb)&(outer>rb)&(abs(p-q)<outer)
    lo2 = (p[valid]-q[valid])**2
    scale = 4*p[valid]*q[valid]
    def half(d):
        return 2*np.arcsin(np.sqrt(np.clip((d**2-lo2)/scale,0,1)))
    low,high = half(rb),half(outer[valid])
    delta = (np.arctan2(y,x)-np.arctan2(v,u))[valid]
    start = np.r_[delta-high,delta+low]
    end = np.r_[delta-low,delta+high]
    weights = np.repeat(np.column_stack((r.direct,r.h))/a.shape[1],a.shape[1],axis=0)[valid]
    weights = np.concatenate((weights,weights))
    # Shift each start to [-pi,pi) and split any wrapped segment.
    left = (start+np.pi)%(2*np.pi)-np.pi
    right = left+(end-start)
    wrap = right>np.pi
    edges = np.r_[left,np.minimum(right,np.pi),np.full(wrap.sum(),-np.pi),
                  right[wrap]-2*np.pi,-np.pi,np.pi]
    step = np.vstack((weights,-weights,weights[wrap],-weights[wrap],np.zeros((2,2))))
    angle,idx = np.unique(edges,return_inverse=True)
    total = np.zeros((len(angle),2))
    np.add.at(total,idx,step)
    vals = np.cumsum(total,axis=0)
    assert np.max(abs(vals[-1]))<1.e-10
    return angle,vals[:-1]


def sample(angle,response,points):
    return response[np.searchsorted(angle,points,side="right")-1]


def lobe(edges,mask):
    i = np.searchsorted(edges,0.,side="right")-1
    if not mask[i]:
        return np.nan,np.nan
    l = np.flatnonzero(~mask[:i])
    h = np.flatnonzero(~mask[i:])
    return np.degrees(edges[(l[-1]+1 if len(l) else 0)]),np.degrees(edges[(h[0]+i if len(h) else -1)])


def main():
    rows,plot = [],[]
    rng = np.random.default_rng(13371337)
    for row in PRED.itertuples():
        r = Response(row)
        a,b = (CAT.loc[k] for k in (row.src,row.dst))
        x,y = (track(r.data.t.values,p) for p in (a,b))
        assert np.allclose(beam(x,y,a.r_R,b.r_R),r.data.w)
        for side in (1,-1):
            t = y*np.array([1.,side,1.])
            angles,val = intervals(x,t,a.r_R,b.r_R,r)
            # Direct 3-D comparison at independent node angles and at the nominal angle.
            test = np.r_[0.,rng.uniform(-np.pi,np.pi,19),rng.normal(0,.1,37)]
            numeric = np.array([r.scores(beam(x,rotate(t,u),a.r_R,b.r_R))[:2] for u in test])
            error = np.max(abs(numeric-sample(angles,val,test)))
            assert error<1.e-10
            mass = np.diff(angles)/(2*np.pi)
            left,right = lobe(angles,val[:,1]>=.5)
            rows.append(dict(kic=row.kic,source=row.source,receiver=row.receiver,relative_sign=side,
                             direct_at_zero=numeric[0,0],response_at_zero=numeric[0,1],
                             lobe_min_deg=left,lobe_max_deg=right,
                             p_half_direct=mass@(val[:,0]>=.5),p_half=mass@(val[:,1]>=.5),
                             mean_direct=mass@val[:,0],mean_response=mass@val[:,1],
                             verification_error=error))
            grid = np.arange(-150,151)/10.
            d,s = sample(angles,val,np.deg2rad(grid)).T
            plot.append(pd.DataFrame(dict(kic=row.kic,relative_sign=side,angle_deg=grid,direct=d,response=s)))
    write(pd.DataFrame(rows),"node_integrals.csv")
    write(pd.concat(plot),"node_curves.csv",fmt="%.8g")


if __name__=="__main__":
    main()
