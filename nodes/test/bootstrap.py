"""Conditional block surrogates through the same masked median at fixed support."""
import numpy as np
import pandas as pd
from shoulders import smooth,exposure_map,PRIMARY,KIC
from orbit import SPLITS,load,write

DRAWS = 2048
BATCH = 64
SMOOTH = .4


def medians(sample,windows):
    value = np.empty((len(sample),sum(len(ii) for ii,_ in windows)))
    for ii,ids in windows:
        value[:,ii] = np.median(sample[:,ids],axis=2)
    return value


def qdraws(q,block):
    coef = exposure_map(q)
    active = np.flatnonzero((coef>0).any(axis=0))
    if not len(active):
        return np.zeros((2,2,DRAWS)),np.zeros(2)
    info = smooth(q,SMOOTH)
    support = np.column_stack((coef[0],np.array([1.,-1.,-1.,1.])@coef))[active]
    loc = active[:,None]+np.arange(-24,25)
    valid = (loc>=0)&(loc<len(q.t))&q.good[np.clip(loc,0,len(q.t)-1)]
    count = valid.sum(axis=1)
    assert count.min()>=7
    windows = []
    for n in np.unique(count):
        ii = np.flatnonzero(count==n)
        windows.append((ii,loc[ii][valid[ii]].reshape(len(ii),n)))
    data = q.fields[PRIMARY]
    baseline = info["level"]
    centered = (data-baseline)/info["scale"]
    # The donor library excludes every contributing cadence in this quarter.
    donor = np.flatnonzero(np.convolve(info["train"].astype(int),np.ones(block,dtype=int),mode="valid")==block)
    assert len(donor)>50
    assert np.isfinite(baseline[loc[valid]]).all()
    # Check the selected-window optimization on the actual observations.
    obs = info["resid"][active]
    check = (data[active]-medians(data[None,:],windows)[0])/info["scale"]
    assert np.allclose(obs,np.clip(check,-5.,5.))
    rng = np.random.default_rng([472311,KIC,q.number,block])
    arrays = np.empty((2,2,DRAWS))
    for j in range(0,DRAWS,BATCH):
        n = len(q.t)
        starts = rng.choice(donor,size=(BATCH,2+n//block))
        indices = (starts[:,:,None]+np.arange(block)).reshape(BATCH,-1)
        # Randomize the position of block boundaries relative to the events.
        keep = np.arange(n)+rng.integers(block,size=(BATCH,1))
        noise = centered[np.take_along_axis(indices,keep,axis=1)]
        for k,y in enumerate((noise,noise+baseline[None,:]/info["scale"])):
            f = np.clip(y[:,active]-medians(y,windows),-5.,5.)
            arrays[k,:,j:j+BATCH] = (f@support).T
    return arrays,obs@support


def main():
    summary = []
    for split in SPLITS:
        qs = load(KIC,split)
        for block in (8,24):
            allq = [qdraws(q,block) for q in qs]
            values = np.sum([a for a,_ in allq],axis=0)
            obs = np.sum([b for _,b in allq],axis=0)
            for k,trend in enumerate(("flat","estimated")):
                for i,term in enumerate(("direct","contrast")):
                    s = values[k,i]
                    lo,mid,hi = np.quantile(s,[.16,.5,.84])
                    summary.append(dict(split=split,block=block,baseline=trend,term=term,n=DRAWS,
                           measured=obs[i],sim16=lo,sim50=mid,sim84=hi,sd=np.std(s),
                           above=(s>=obs[i]).sum(),tail=(1+(s>=obs[i]).sum())/(1+DRAWS)))
    write(pd.DataFrame(summary),"k27_blocks.csv")
    print(pd.DataFrame(summary).round(4).to_string(index=False))


if __name__=="__main__":
    main()
