"""Catalog-level sensitivity to a moving point source with intermittent detections."""
from search import ROOT,SCR,GRID,paths,select,mask_groups,file_for,A
import numpy as np,pandas as pd,sys
from scipy.spatial import cKDTree
# One trial in each configuration has a copy in the same actual field.
CONFIG=[(1.,.6,0.),(.85,1.,.25),(.6,1.,.25),(.85,1.5,.75)]
N=80
def test(t,obs):
    rng=np.random.default_rng(21638+t.field)
    groups=mask_groups(obs)
    n=len(obs)
    tr=paths(t,obs)
    actual=[]
    for i,r in enumerate(obs.itertuples()):
        data=select(file_for(r))
        tree=cKDTree(data[['x','y']].to_numpy())
        d,_=tree.query(tr[i],distance_upper_bound=5.0000001)
        actual.append(d)
    actual=np.stack(actual)
    result=[]
    for p,sigma,jitter in CONFIG:
        # Draw on continuous parallax, never restricted to a search grid point.
        q=rng.uniform(A/5000,A/550,N)
        # Large-scale scheduled timing error plus catalog uncertainty.
        true=paths(t,obs,grid=A/q)
        rate=(paths(t,obs,days=np.ones(n)*.05,grid=A/q)-true)/.05
        pos=true+rate*rng.normal(size=(n,2,N,1))*jitter+rng.normal(size=true.shape)*sigma
        have=rng.random(size=pos.shape[:3])<p
        for axis in (0,1):
            # For each axis add one object to that track family, keeping the
            # original static and moving clutter in the other detections.
            dist=np.linalg.norm(tr[:,axis,None,:,:]-pos[:,axis,:,None,:],axis=-1)
            dist[~have[:,axis]]=np.inf
            d=np.minimum(actual[:,axis,None,:],dist)
            matches=d<=5.
            by_group=np.stack([matches[g].sum(axis=0) for g in groups])
            frac=by_group/np.array([len(g) for g in groups])[:,None,None]
            early=np.concatenate(groups[:2])
            tie=np.maximum(5.-d[early],0.).sum(axis=0)
            k=np.argmax(np.minimum(frac[0],frac[1])*10000+by_group[:2].sum(axis=0)+tie/1000.,axis=1)
            score=frac[:,np.arange(N),k].min(axis=0)
            errors=abs(A/GRID[k]-q)
            exact=dist[:,np.arange(N),k]<=5.
            near=errors<=5.
            result.append(dict(field=t.field,axis=axis,probability=p,sigma=sigma,jitter_days=jitter,n=N,
                localized=int(near.sum()),sustained=int(((score>=.5)&near).sum()),
                all_four=int(((score>=1.)&near).sum()),median_offset=float(np.median(errors)),
                mean_detected=float(have[:,axis].sum(axis=0).mean()),mean_matched=float(exact.sum(axis=0).mean())))
    return result
def main():
    cat=pd.read_csv(ROOT/'targets.csv')
    epochs=pd.read_csv(ROOT/'epochs.csv')
    out=[]
    for t in cat.itertuples():
        obs=epochs[epochs.field==t.field].copy().reset_index(drop=True)
        if not all(file_for(r).exists() for r in obs.itertuples()):
            if '--partial' in sys.argv:continue
            raise FileNotFoundError(t.name)
        out.extend(test(t,obs))
    d=pd.DataFrame(out)
    print(d.groupby(['probability','sigma','jitter_days'])[['n','localized','sustained','all_four']].sum())
    if '--partial' not in sys.argv:
        d.to_csv(ROOT/'injections.csv',index=False)
if __name__=='__main__':main()
