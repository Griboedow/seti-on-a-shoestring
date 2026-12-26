"""Forward Monte Carlo for the two TESS coadds, with shared photon and read noise."""
import sys
import time

import numpy as np
import pandas as pd
from scipy.special import ndtr

from acquire import ROOT,SCRATCH

SCENES = ([(r,1.,.005) for r in (200,1000,5000,20000,50000)]
          +[(20000,1.,0.),(20000,1.,.03),(20000,.75,.005),(20000,.50,.005)])
FULL = [.1,.25,.5,1.,1.5,2.,3.,4.,6.,10.,20.]
PROFILES = [(0.,0.)]+[(d,d) for d in FULL]+[(d,eq) for eq in (1.,2.) for d in FULL if d>eq and d>=2]
SKY = 180.
N = 131072
BANK = 65536
BATCH = 2048


def gaussian(x):
    edges = np.arange(-1.5,2.)
    return np.diff(ndtr((edges-x[...,None])/.65),axis=-1)


def distribution(dx,dy,offset):
    x,y = offset
    px,py = gaussian(x+dx),gaussian(y+dy)
    total = gaussian(np.asarray(x)).sum()*gaussian(np.asarray(y)).sum()
    return (px[...,None,:]*py[...,None]/total).reshape(dx.shape+(9,))


def sample(rng,scene,fractions):
    rate,crowd,jitter = scene
    dx,dy = rng.normal(0,jitter,(2,)+fractions.shape)
    light = distribution(dx,dy,(.12,-.08))*(1-fractions[...,None])*crowd
    if crowd<1:
        light += distribution(dx,dy,(1.02,.52))*(1-crowd)
    reads = rng.poisson(2*(SKY+rate*light))+rng.normal(0,9.,light.shape)
    return coadd(reads,rate)


def coadd(reads,rate):
    """Last axes are 10 2-second reads and 9 pixels. Return each fast sample
    and its contribution to six times the slow minus the fast sum."""
    all_reads = reads.sum(axis=-2)
    kept = all_reads-reads.min(axis=-2)-reads.max(axis=-2)
    fast = (all_reads.sum(axis=-1)/20-9*SKY)/rate
    differential = (kept.sum(axis=-1)/16-9*SKY)/rate-fast
    return np.stack((fast,differential),axis=-1)


def overlaps(start,duration,eq):
    left = np.arange(20)*2.
    dt = np.minimum(start[:,None]+duration,left+2)-np.maximum(start[:,None],left)
    if duration==0:
        return np.zeros((len(start),2,10))
    return (np.clip(dt,0.,2.)*(eq/duration)/2).reshape(-1,2,10)


def signals(products,j):
    """The center of each simulated event is in group 4, with up to group 5 affected."""
    f = products[...,0].reshape(len(j),-1)
    l = products[...,1].sum(axis=2)
    ix = np.arange(len(j))[:,None]
    n = j[:,None]+np.arange(2)
    i = n//6
    base = sum(np.median(f[ix[:,:,None],n[:,:,None]+s*np.arange(1,7)],axis=-1)
               for s in (-1,1))/2
    lbase = sum(np.median(l[ix[:,:,None],i[:,:,None]+s*np.arange(1,5)],axis=-1)
                for s in (-1,1))/2
    d = base-f[ix,n]
    loss = l[ix,i]-lbase
    neighbor = base-np.minimum(f[ix,n-1],f[ix,n+1])
    return d,loss,neighbor


def noise_bank(rng,scene,size):
    slots = [sample(rng,scene,np.zeros((BATCH,6,10))) for _ in range(size//BATCH)]
    bank = np.concatenate(slots,axis=0)
    # Independent reference sequences for the robust scales.
    values = []
    for _ in range(size//BATCH):
        products = bank[rng.integers(len(bank),size=(BATCH,10))]
        d,l,_ = signals(products,rng.integers(24,30,size=BATCH))
        values.append(np.column_stack((d[:,0],l[:,0])))
    x = np.concatenate(values)
    scales = 1.4826*np.median(abs(x-np.median(x,axis=0)),axis=0)
    return bank,scales


def select(d,l,neighbor,sd,sl,crowd):
    p = d/crowd
    passed = ((d>=.005)&(d<=.15)&(d>=8*sd)&(p>=6*sd/crowd)&(p>=.5*d)
              &(p<=2*d)&(neighbor<=.35*d))
    ok = passed & (l>=6*sl) & (l>=.65*d) & (l<=1.35*d)
    strength = np.minimum(d/sd,l/sl)
    best = np.where(ok,strength,-np.inf).argmax(axis=1)
    i = np.arange(len(d))
    accepted = ok.any(axis=1)
    depth = np.where(accepted,d[i,best],np.nan)
    return passed.any(axis=1),accepted,depth


def simulate(rng,scene,bank,scales,duration,eq,n):
    results = []
    rate,crowd,jitter = scene
    for _ in range(n//BATCH):
        clock = rng.uniform(0,120,BATCH)
        j = 24+np.floor(clock/20).astype(int)
        phase = clock%20
        products = bank[rng.integers(len(bank),size=(BATCH,10))]
        # Replace both fast samples and both contributions to the slow sums.
        # All other reads are independent of these two in this pointing model.
        change = sample(rng,scene,overlaps(phase,duration,eq))
        flat = products.reshape(BATCH,60,2)
        assert np.shares_memory(flat,products)
        flat[np.arange(BATCH)[:,None],j[:,None]+np.arange(2)] = change
        d,l,neighbor = signals(products,j)
        passed,ok,depth = select(d,l,neighbor,*scales,crowd)
        boundary = np.where(clock+duration>120,2,np.where(phase+duration>20,1,0))
        results.append((boundary,passed,ok,depth))
    category,passed,ok,depth = (np.concatenate(series) for series in zip(*results))
    paired = (ok[::2]&ok[1::2]&(depth[1::2]>=.75*depth[::2])&(depth[1::2]<=1.25*depth[::2]))
    row = dict(rate=rate,crowd=crowd,jitter=jitter,duration=duration,equiv=eq,
               sd=scales[0],sl=scales[1],trials=n,fast=passed.sum(),hits=ok.sum(),
               pairs=len(paired),repeated=paired.sum(),
               median_depth=np.nanmedian(depth) if ok.any() else np.nan)
    for k,label in enumerate(['within','cross20','cross120']):
        row[label] = (category==k).sum()
        row[label+'_hits'] = ((category==k)&ok).sum()
    return row


def main(quick=False):
    SCRATCH.mkdir(exist_ok=True)
    accumulated = []
    for i,scene in enumerate(SCENES):
        cache = SCRATCH/f'scene_{i}.csv'
        if not quick and cache.exists():
            accumulated.append(pd.read_csv(cache,float_precision='round_trip'))
            continue
        rng = np.random.default_rng([260926,i])
        begin = time.monotonic()
        bank,scales = noise_bank(rng,scene,BATCH if quick else BANK)
        rows = []
        for duration,eq in ([(2.,2.),(4.,2.)] if quick else PROFILES):
            rows.append(simulate(rng,scene,bank,scales,duration,eq,BATCH if quick else N))
            if len(rows)%5==0 or quick:
                print(scene,len(rows),rows[-1]['hits'],round(time.monotonic()-begin,1),flush=True)
        table = pd.DataFrame(rows)
        if not quick:
            table.to_csv(cache,index=False)
        accumulated.append(table)
        if quick:
            break
    if not quick:
        table = pd.concat(accumulated)
        table.to_csv(ROOT/'response.csv',index=False,float_format='%.10g')
        print(table[table.equiv==2].pivot(index=['rate','crowd','jitter'],columns='duration',values='hits'))


if __name__ == '__main__':
    main('--quick' in sys.argv)
