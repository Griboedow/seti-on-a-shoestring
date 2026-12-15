"""Conditional sensitivity with artificial W3 brightening in both pair members."""
from functools import lru_cache
import numpy as np
import pandas as pd
from scipy.stats import hypergeom
from astrometry import SCR,HERE

@lru_cache(maxsize=40000)
def pmf(n,npost,nhit):
    return hypergeom.pmf(np.arange(nhit+1),n,npost,nhit)

def upper(n,post,hits,observed):
    p=np.array([1.])
    for g in np.flatnonzero(hits):
        p=np.convolve(p,pmf(n[g],post[g],hits[g]))
    return float(p[observed:].sum())

def sensitivity(path,reps=1000):
    raw=np.load(path)
    past,block,margin=raw['past'],raw['block'],raw['margin']
    both=margin.min(axis=1)>0
    assert np.array_equal(both,raw['red'].all(axis=1))
    count=lambda sel: np.bincount(block[sel],minlength=int(block.max())+1)
    n,post,hits=np.bincount(block),count(past),count(both)
    N=post.sum()
    rng=np.random.default_rng(20260679)
    # Under the stratified null, how many existing double-tail systems are in the past arm?
    old=rng.hypergeometric(hits,n-hits,post,size=(reps,len(post)))
    baseline=old.sum(axis=1)
    passes=np.array([upper(n,post,hits,x)<=.01 for x in range(int(hits.sum())+1)])
    output=[]
    for amp in [.10,.20,.40]:
        enhanced=margin.min(axis=1)+amp>0
        promote=count(enhanced&~both)
        gain=rng.hypergeometric(promote,n-hits-promote,post-old)
        k_needed=[]
        for row in range(reps):
            old_success=baseline[row]
            if passes[old_success]:
                k_needed.append(0)
                continue
            # Randomly order the post cases whose joint classification can switch.
            # Adding a post hit raises the observed count by one and the conditional
            # null count by at most one, so the exact p value is non-increasing.
            k=int(gain[row].sum())
            if k==0:
                k_needed.append(N+1)
                continue
            limit=min(200,k)
            # Drawing a prefix without replacement avoids allocating a full permutation.
            sample=rng.choice(k,size=limit,replace=False,shuffle=True)
            ordered=np.searchsorted(np.cumsum(gain[row]),sample,side='right')
            lo,hi=0,limit+1
            while hi-lo>1:
                g=(lo+hi)//2
                total=hits+np.bincount(ordered[:g],minlength=len(hits))
                if upper(n,post,total,old_success+g)<=.01:hi=g
                else:lo=g
            if hi>limit:
                assert limit==k
                k_needed.append(N+1)
                continue
            # In a random ordering of all N post pairs, the rank of the g-th
            # effective injection has this shifted beta-binomial distribution.
            u=rng.beta(hi,k-hi+1)
            k_needed.append(hi+rng.binomial(N-k,u))
        kn=np.asarray(k_needed)
        row=dict(w3_mag=amp,reps=reps,n_post=N,
               fraction_both_recovered=float(enhanced.mean()),
               baseline_pass=float((kn==0).mean()),
               n50=int(np.quantile(kn,.50,method='higher')),n90=int(np.quantile(kn,.90,method='higher')))
        for x in [10,25,50,100,200]:
            row[f'power_{x}']=float((kn<=x).mean())
        output.append(row)
        print(row,flush=True)
    return pd.DataFrame(output)

if __name__=='__main__':
    sensitivity(SCR/'outcomes.npz').to_csv(HERE/'power.csv',index=False,float_format='%.8g',lineterminator='\n')
