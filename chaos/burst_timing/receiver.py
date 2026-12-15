"""Two allowed residues of a wrapped timing map. Only relative gaps enter the receiver."""
from dataclasses import dataclass
import numpy as np

BANK=np.arange(8*64,64*64+1)/64
TAU=2*np.pi

def stretches(groups,merge=.1,maximum=180.):
    for tick,t in groups:
        if len(t)<2:
            continue
        t=t[np.r_[True,np.diff(t)>=merge]]
        for x in np.split(t,np.flatnonzero(np.diff(t)>maximum)+1):
            if len(x)>=2:
                yield tick,x

@dataclass
class Sample:
    x: np.ndarray
    left: np.ndarray
    blocks: list

    @property
    def n(self):
        return len(self.left)

    def coordinates(self,k=2):
        return self.x[self.left+1]-k*self.x[self.left]

def sample(groups,merge=.1,maximum=180.):
    values=[]
    pairs=[]
    blocks=[]
    offset=0
    for _,t in stretches(groups,merge,maximum):
        gaps=np.diff(t)
        mask=gaps>=1
        keep=np.flatnonzero(mask)
        indices=np.flatnonzero(mask[1:] & mask[:-1])
        values.append(np.log(gaps[mask]))
        pairs.append(offset+np.searchsorted(keep,indices))
        for j in range(0,len(mask),12):
            i,stop=np.searchsorted(keep,[j,j+12])
            if stop>i:
                blocks.append(slice(offset+i,offset+stop))
        offset+=len(keep)
    if not values:
        return Sample(np.empty(0),np.empty(0,dtype=int),[])
    return Sample(np.concatenate(values),np.concatenate(pairs),blocks)

def fit(s,k):
    z=s.coordinates(k)
    if len(z)==0:
        raise ValueError('No discovery pairs')
    # Equally spaced bank. Accumulate powers of each pair's exact complex step.
    bank=np.empty((len(z),len(BANK)),dtype=complex)
    bank[:,0]=np.exp(2j*TAU*z*BANK[0])
    bank[:,1:]=np.exp(2j*TAU*z[:,None]/64)
    np.cumprod(bank,axis=1,out=bank)
    means=bank.mean(0)
    j=int(np.argmax(np.abs(means)))
    return dict(k=k,f=float(BANK[j]),phase=float((np.angle(means[j])/(2*TAU))%.5),
                amplitude=float(abs(means[j])))

def train(s):
    return [fit(s,k) for k in (2,1,0)]

def components(r):
    # cos(4 pi r) from the sign-bearing first harmonic.
    c=np.cos(TAU*r)
    weight=2*c*c-1
    positive=c>=0
    left=np.where(positive,weight,0).sum(axis=-1)
    right=np.where(positive,0,weight).sum(axis=-1)
    return 2*np.minimum(left,right)/r.shape[-1],positive.sum(axis=-1)

def at(s,model,reverse=False):
    a,b=s.x[s.left],s.x[s.left+1]
    if reverse:
        a,b=b,a
    return components(model['f']*(b-model['k']*a)-model['phase'])

def metrics(s,models):
    if s.n==0:
        return dict(pairs=0,slot0=0,slot1=0,score=-2.,ratio=-2.,lattice=-2.,backward=-2.,shape=False)
    (score,n0),(ratio,_),(lattice,_), (backward,_)=[at(s,m) for m in models]+[at(s,models[0],True)]
    shape=(s.n>=40 and score>=.12 and min(n0,s.n-n0)>=8 and score>max(ratio,lattice,backward))
    return dict(pairs=s.n,slot0=int(n0),slot1=int(s.n-n0),score=float(score),ratio=float(ratio),
                lattice=float(lattice),backward=float(backward),shape=bool(shape))

def nulls(s,model,rng,n=999):
    def score(y):
        return components(y[:,s.left+1]-2*y[:,s.left]-model['phase'])[0]
    x=s.x*model['f']
    y=np.broadcast_to(x,(n,len(x))).copy()
    for block in s.blocks:
        rng.permuted(y[:,block],axis=1,out=y[:,block])
    permuted=score(y)
    cell=score(np.floor(x)+rng.random(y.shape))
    return permuted,cell

def tails(score,nulls):
    return tuple(float((1+np.sum(x>=score))/(1+len(x))) for x in nulls)

def decision(row,probs):
    return row['shape'] and max(probs)<=.005
