"""Chronological out-of-sample tests on a repeating FRB's fluences and arrival phases."""
from decimal import Decimal
import csv
import hashlib
import json
import sys
import numpy as np
from get import HERE,local

SOURCE='https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?-source=J/other/Nat/598.267&-out.all=1&-out.max=unlimited'
DT=86400/1e9
GRID=.1+np.arange(int(1.9*16384)+1)/16384

def events():
    raw=local('xml',SOURCE)
    rows=[s.split('\t') for s in raw.splitlines() if s.split('\t')[0].strip().isdigit()]
    assert len(rows)==1652
    data=sorted((int(Decimal(r[2])*10**9),int(Decimal(r[10])*10000)) for r in rows)
    assert all(t<s for (t,_),(s,_) in zip(data,data[1:]))
    return np.array(data,dtype=np.int64)

def split(data,merge=.1):
    t=data[:,0]
    day=t//10**9
    new=np.r_[True,(np.diff(t)*DT>=merge)|(np.diff(day)!=0)]
    x=np.stack((t[new],np.add.reduceat(data[:,1],np.flatnonzero(new))),axis=1)
    breaks=np.flatnonzero((np.diff(x[:,0])*DT>1800)|(np.diff(x[:,0]//10**9)!=0))+1
    groups=[g for g in np.split(x,breaks) if len(g)>=12]
    sizes=np.cumsum([len(g) for g in groups])
    d=int(np.searchsorted(sizes,sizes[-1]/2)+1)
    return groups,d,len(x)

def times(groups):
    return [(g[:,0]-g[0,0])*DT for g in groups]

def ranks(v):
    return 3*np.argsort(np.argsort(v,kind='stable'))//len(v)

def counts(seqs):
    return np.bincount(np.concatenate([9*z[:-2]+3*z[1:-1]+z[2:] for z in seqs]),
                       minlength=27).reshape(3,3,3)

def gain(a,b):
    def pp(c):
        return (c+.5)/(c.sum(axis=-1,keepdims=True)+1.5)
    return float((b*np.log2(pp(a)/pp(a.sum(axis=0)))).sum()/b.sum())

def phase(ts,f):
    fs=np.atleast_1d(f)
    power=np.zeros(len(fs))
    for t in ts:
        for i in range(0,len(fs),4096):
            vals=np.exp((2j*np.pi)*fs[i:i+4096,None]*t)
            power[i:i+4096]+=abs(vals.sum(1))**2/len(t)
    return power/len(ts)

def pick(ts):
    x=phase(ts,GRID)
    j=int(np.argmax(x))
    return dict(bin=j,freq=float(GRID[j]),train_power=float(x[j]))

def train(data):
    groups,d,_=split(data)
    marks=[ranks(g[:,1]) for g in groups]
    chosen=pick(times(groups[:d]))
    chosen['counts']=counts(marks[:d]).ravel().tolist()
    chosen['split']=d
    chosen['sample']=hashlib.sha256(data.astype('<i8').tobytes()).hexdigest()
    chosen['plan']=hashlib.sha256((HERE/'protocol.md').read_bytes()+(HERE/'arrivals.py').read_bytes()).hexdigest()
    return chosen

def assess(ts,f,rng):
    actual=float(phase(ts,f)[0])
    null=np.array([phase([t+rng.uniform(-5,5,len(t)) for t in ts],f)[0] for _ in range(499)])
    return actual,float((1+(null>=actual).sum())/500),null

def trajectory(groups,d,rng):
    marks=[ranks(g[:,1]) for g in groups]
    a,b=counts(marks[:d]),counts(marks[d:])
    real=gain(a,b)
    null=[]
    for _ in range(499):
        shuffled=[np.concatenate([rng.permutation(z[j:j+12]) for j in range(0,len(z),12)]) for z in marks]
        null.append(gain(counts(shuffled[:d]),counts(shuffled[d:])))
    return real,float((1+np.sum(np.array(null)>=real))/500),null,a,b

def inject(groups,d,rng,loss):
    marks=[]
    for g in groups:
        z=rng.integers(0,2,size=len(g))
        z[:2]=rng.integers(0,3,size=2)
        for i in range(2,len(g)):
            z[i]=(z[i-1]+z[i-2]+z[i])%3
        # Reassign observed fluences in latent symbol order; lose events before ranking.
        f=np.sort(g[:,1])[np.argsort(np.argsort(z+rng.random(len(z))))]
        f=f[rng.random(len(f))>=loss]
        if len(f)>=3:
            marks.append(ranks(f))
        else:
            marks.append(np.array([],dtype=int))
    return gain(counts(marks[:d]),counts(marks[d:]))

def clock(ts,d,rng,fraction):
    f=GRID[18735]
    locked=[]
    for t in ts:
        offset=rng.random()
        tt=(np.round(t*f-offset)+offset+rng.normal(0,.02,len(t)))/f
        locked.append(np.where(rng.random(len(t))<fraction,tt,t))
    chosen=pick(locked[:d])
    test,p,_=assess(locked[d:],chosen['freq'],rng)
    return [fraction,f,chosen['freq'],chosen['train_power'],test,p]

def table(name,header,rows):
    with (HERE/(name+'.csv')).open('w',newline='') as f:
        writer=csv.writer(f,lineterminator='\n')
        writer.writerow(header)
        writer.writerows(rows)

def validate(data,locked):
    rng=np.random.default_rng(20261215)
    groups,d,n=split(data)
    ts=times(groups)
    test,p,null=assess(ts[d:],locked['freq'],rng)
    tr,pt,nt,a,b=trajectory(groups,d,rng)
    alt,da,_=split(data,0)
    un,pu,nu,_,_=trajectory(alt,da,rng)
    print('FAST',n,len(groups),d,sum(map(len,groups[:d])),sum(map(len,groups[d:])),tr,pt,un,pu,test,p,flush=True)
    table('epochs',['set','mjd_day','events','span_s','power_at_frozen_freq','rank_sequence','arrival_ticks_from_start'],
          [('D' if j<d else 'V',g[0,0]//10**9,len(g),round(t[-1],6),phase([t],locked['freq'])[0],
            ''.join(map(str,ranks(g[:,1]))),' '.join(map(str,g[:,0]-g[0,0]))) for j,(g,t) in enumerate(zip(groups,ts))])
    table('contexts',['older','previous','next','discovery','validation'],
          [(*ix,a[ix],b[ix]) for ix in np.ndindex(a.shape)])
    table('nulls',['gain','unmerged_gain','timing_power'],zip(nt,nu,null))
    table('fast',['merged_count','gain','p_gain','unmerged_gain','p_unmerged','timing_power','p_timing'],
          [[n,tr,pt,un,pu,test,p]])
    draws=[(loss,i,inject(groups,d,rng,loss)) for loss in [0,.15,.35] for i in range(100)]
    table('lost_events',['loss','rep','gain'],draws)
    clocks=[clock(ts,d,rng,f) for f in [.25,.5,.75]]
    table('clock',['fraction','frequency','selected_hz','discovery','validation','p'],clocks)
    print(clocks,flush=True)

if __name__=='__main__':
    data=events()
    path=HERE/'frequency.json'
    choice=train(data)
    if sys.argv[1]=='train':
        path.write_text(json.dumps(choice,indent=2)+'\n')
        print(choice)
    else:
        assert json.loads(path.read_text())==choice
        validate(data,choice)
