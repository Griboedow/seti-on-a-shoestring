"""Time-domain complex autocorrelation on selected Breakthrough Listen GBT ranges."""
import csv
import json
import sys
import hashlib
import numpy as np
from scipy import fft
from get import FS, N, HERE, PULSES, fetch, spec

L = np.arange(32,769)
W = 8192
def align(i):
    raw = fetch(i)
    _,_,k,mid = spec(i)
    freq = mid + (31.5-k-np.arange(12))*2.9296875
    delays = np.rint(4148.808*560.57*(freq**-2 - freq.mean()**-2)*FS).astype(int)
    # Discard both edges so no delay wraps into another window.
    v = np.stack([np.roll(a,-d,axis=0) for a,d in zip(raw,delays)])
    v = (v[...,0] + np.complex64(1j)*v[...,1]).transpose(0,2,1).reshape(24,-1)
    power = np.abs(v)**2
    p = (power / power.mean(1,keepdims=True)).mean(0)
    cs = np.cumsum(np.r_[0.,p], dtype=np.float64)
    centers = np.arange(W//2+max(abs(delays)),len(p)-W//2-max(abs(delays)),256)
    sums = cs[centers+1024]-cs[centers-1024]
    med = np.median(sums)
    z = (sums.max()-med) / (1.4826*np.median(abs(sums-med)))
    peak = centers[sums.argmax()]
    possible = np.arange(centers.min(),centers.max(),W)
    possible = possible[np.abs(possible-peak) > .006*FS+W/2]
    selected = possible[np.linspace(0,len(possible)-1,32,dtype=int)]
    assert len(set(selected))==32
    windows = np.stack([v[:,c-W//2:c+W//2] for c in np.r_[peak,selected]])
    return windows, float(z), float((peak-N)*1000/FS), float(freq.min()),float(freq.max())

def contrast(v):
    x = v - v.mean(axis=-1,keepdims=True)
    spec = fft.fft(x,2*W,axis=-1)
    numerator = np.abs(fft.ifft(np.abs(spec)**2,axis=-1)[...,L])**2
    cs = np.cumsum(np.abs(x)**2,axis=-1,dtype=float)
    scale = cs[...,W-L-1]*(cs[...,[-1]]-cs[...,L-1])
    score = np.mean(numerator/scale,axis=-2)
    return score/np.median(score,axis=-1,keepdims=True)

def mimic(x,lag,a):
    # Fixed phase rotation. Incoherent channel combination also allows different angles.
    y = x.copy()
    y[...,lag:] += a*np.exp(.71j)*x[...,:-lag]
    return y

def one(i, frozen=None):
    rng = np.random.default_rng(1320+i)
    v,z,dt,lo,hi = align(i)
    on, *off = [contrast(x) for x in v]
    if frozen is None:
        frozen = int(L[np.argmax(on)])
    j = frozen-32
    shuffled = [contrast(v[0]*np.exp(1j*rng.uniform(0,2*np.pi,v[0].shape)).astype(np.complex64))[j]
                for rep in range(32)]
    levels = [0,.01,.02,.04,.08]
    rows = []
    for a in levels:
        for r,x in enumerate(v[1:]):
            y = off[r] if not a else contrast(mimic(x,frozen,a))
            rows.append([i,a,r,y[j],np.max(np.delete(np.asarray(off)[:,j],r)),
                         int(L[np.argmax(y)]),shuffled[r] if not a else ''])
    record = dict(burst=i,z=z,offset_ms=dt,low_MHz=lo,high_MHz=hi,lag=frozen,
                  own_best=int(L[np.argmax(on)]),on=float(on[j]),
                  max_off=float(max(x[j] for x in off)),max_scramble=float(max(shuffled)))
    record['passes'] = z>=7 and record['on']>max(record['max_off'],record['max_scramble'])
    print(record,flush=True)
    return record, rows, on

def run(train):
    lock = HERE/'discovery.json'
    fingerprint = hashlib.sha256((HERE/'protocol.md').read_bytes()+ (HERE/'volts.py').read_bytes()
                                 + (HERE/'get.py').read_bytes()).hexdigest()
    if train:
        a,_,_ = one(1)
        lock.write_text(json.dumps({'sha256':fingerprint,'result':a},indent=2)+'\n')
        return
    discovery = json.loads(lock.read_text())
    assert fingerprint==discovery['sha256']
    lag = discovery['result']['lag']
    rows = [one(i,lag) for i in PULSES]
    for name,head,body in [
        ('bursts',list(rows[0][0]),[list(r.values()) for r,_,_ in rows]),
        ('controls',['burst','copy_amplitude','trial','score','max_other_off','own_best','scrambled_on'],
         [s for _,data,_ in rows for s in data]),
        ('lag_profiles',['samples',*PULSES],zip(L,*[np.round(s,7) for _,_,s in rows]))]:
        with (HERE/(name+'.csv')).open('w',newline='') as f:
            writer = csv.writer(f,lineterminator='\n')
            writer.writerow(head)
            writer.writerows(body)

if __name__=='__main__':
    run(sys.argv[1]=='train')
