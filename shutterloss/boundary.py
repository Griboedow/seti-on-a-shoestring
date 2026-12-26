"""Fresh draws for the adjacent-sample veto, including coherent motion."""
import sys
import time

import numpy as np
import pandas as pd

from response import (SCENES,BANK,N,BATCH,ROOT,SCRATCH,coadd,distribution,
                      noise_bank,overlaps,sample,select,signals,SKY)

PULSES = [(2.,2.,False),(3.,2.,False),(4.,2.,False),(4.,2.,True),(2.,1.5,True),(2.,1.5,False)]
BLOCK = 128
TRIALS = 32768


def loss(start,width,equiv,slope):
    if not slope:
        return overlaps(start,width,equiv)
    # Integral of a trapezoid of unit height and ramp duration width/4.
    edge = width/4
    t = np.clip(np.arange(21)*2.-start[:,None],0.,width)
    ramp = lambda z: np.maximum(0,z)**2
    primitive = (ramp(t)-ramp(t-edge)-ramp(t-3*edge)+ramp(t-width))/(2*edge)
    y = np.diff(primitive,axis=1)*equiv/(1.5*width)
    return y.reshape(-1,2,10).clip(0,1)


def vibrating(rng,size,rms,period,attenuation=None,j=None):
    """Entire 1,200 second experiment. Pointing sampled at the midpoint of each read."""
    phase = rng.uniform(0,2*np.pi,(size,1))
    dx = np.sqrt(2)*rms*np.sin(phase+2*np.pi*(np.arange(600)*2+1)/period)
    light = distribution(dx,np.zeros_like(dx),(.12,-.08))
    if attenuation is not None:
        k = j[:,None]*10+np.arange(20)
        light[np.arange(size)[:,None],k] *= 1-attenuation.reshape(size,20,1)
    data = rng.poisson(2*(SKY+20000*light)) + rng.normal(0,9.,light.shape)
    return coadd(data.reshape(size,10,6,10,9),20000)


def vibration_noise(rng,rms,period,n):
    samples = []
    for _ in range(n//BLOCK):
        j = rng.integers(24,30,BLOCK)
        d,l,_ = signals(vibrating(rng,BLOCK,rms,period),j)
        samples.append(np.column_stack((d[:,0],l[:,0])))
    x = np.concatenate(samples)
    return 1.4826*np.median(abs(x-np.median(x,axis=0)),axis=0)


def test(rng,scene,bank,scales,profile,n,period=0.):
    width,eq,sloped = profile
    rate,crowd,jitter = scene
    size = BLOCK if period else BATCH
    outcomes = []
    for _ in range(n//size):
        start = rng.uniform(0,120,size)
        j = 24+np.floor(start/20).astype(int)
        phase = start%20
        removed = loss(phase,width,eq,sloped)
        if period:
            product = vibrating(rng,size,jitter,period,removed,j)
        else:
            product = bank[rng.integers(len(bank),size=(size,10))]
            z = product.reshape(size,60,2)
            assert np.shares_memory(z,product)
            z[np.arange(size)[:,None],j[:,None]+np.arange(2)] = sample(rng,scene,removed)
        d,l,neighbor = signals(product,j)
        _,before,_ = select(d,l,neighbor,*scales,crowd)
        # 0.35 D / 3.5 = 0.10 D.
        _,after,_ = select(d,l,neighbor*3.5,*scales,crowd)
        assert np.all(~after|before)
        outcomes.append(np.column_stack((before,after,phase+width>20,start+width>120)))
    b,a,c20,c120 = np.concatenate(outcomes).T
    return dict(rate=rate,crowd=crowd,jitter=jitter,period=period,width=width,equiv=eq,
        slope=int(sloped),sd=scales[0],sl=scales[1],trials=n,before=b.sum(),after=a.sum(),
        retained=a.sum()/b.sum() if b.any() else np.nan,
        cross20=(a&c20&~c120).sum(),cross120=(a&c120).sum(),within=(a&~c20).sum())


def main(quick=False):
    SCRATCH.mkdir(exist_ok=True)
    records = []
    scenes = [(scene,0.) for scene in SCENES]
    scenes += [((20000,1.,r),p) for r in (.01,.03) for p in (8.,28.)]
    for i,(scene,period) in enumerate(scenes):
        if quick and i not in (3,9):
            continue
        file = SCRATCH/f'boundary_{i}.csv'
        if not quick and file.exists():
            records.append(pd.read_csv(file,float_precision='round_trip'))
            continue
        start = time.monotonic()
        rng = np.random.default_rng([210926,i,1501])
        if period:
            n = BLOCK*2 if quick else TRIALS
            bank = None
            scales = vibration_noise(rng,scene[2],period,n)
        else:
            n = BATCH if quick else N
            bank,scales = noise_bank(rng,scene,BATCH if quick else BANK)
        print(i,scene,period,'scales',scales,flush=True)
        rows = []
        for profile in PULSES:
            r = test(rng,scene,bank,scales,profile,n,period)
            rows.append(r)
            print(i,profile,r['before'],r['after'],round(time.monotonic()-start,1),'s',flush=True)
        table = pd.DataFrame(rows)
        if not quick:
            table.to_csv(file,index=False)
        records.append(table)
    table = pd.concat(records)
    if not quick:
        table.to_csv(ROOT/'boundary.csv',index=False,float_format='%.10g')


if __name__ == '__main__':
    main('--quick' in sys.argv)
