"""Receiver for sector grids with a uniformly filled but predictable fractional phase."""
from pathlib import Path
import numpy as np

HERE = Path(__file__).resolve().parent
T = 1000
TRAIN = 400
N = 48
ORDER = (2,4,8)
DIV = (0,400,600,800,1000)
TAU = 2*np.pi
DIGITS = np.exp2(-np.arange(1,53,dtype=float))
WORD = np.array(list(map(int,"1001101110001010100111100010110")))


def cycle():
    # Concatenate lexicographically ordered Lyndon words with lengths dividing 8.
    state = [0]*9
    seq = []
    def visit(t,p):
        if t==9:
            if 8%p==0:
                seq.extend(state[1:p+1])
            return
        state[t] = state[t-p]
        visit(t+1,p)
        if state[t-p]==0:
            state[t] = 1
            visit(t+1,t)
    visit(1,1)
    assert len(seq)==256
    return np.array(seq)


def fractions(b):
    return np.lib.stride_tricks.sliding_window_view(b,52,axis=-1)@DIGITS


def schedule(order):
    result = []
    for trial in range(N):
        rng = np.random.default_rng([90257,order,trial])
        k = rng.integers(order,size=T)
        true = rng.uniform(-np.pi,np.pi)
        jitter = rng.standard_normal(T)
        u = fractions(rng.integers(2,size=T+51))
        independent = rng.random(T)
        pairs = independent.copy()
        pairs[1::2] = 2*pairs[::2]%1
        table = fractions(WORD[(np.arange(T+51)+rng.integers(31))%31])
        phase = rng.integers(256)
        wheel = fractions(cycle()[(np.arange(T+51)+phase)%256])
        count = (np.arange(T)+phase)//256%order
        result.append((k,true,jitter,u,independent,pairs,table,wheel,count))
    return [np.asarray(v) for v in zip(*result)]


def sources(order):
    k,true,jitter,u,independent,pairs,table,wheel,count = schedule(order)
    zero = np.zeros_like(k)
    for name,x,p in [("double",u,k),("independent",independent,k),("pairs",pairs,k),
                     ("center",np.full_like(u,.5),k),("period31",table,zero),
                     ("table31",table,k),("no_sector",u,zero),
                     ("counter",wheel,count),("table256",wheel,k)]:
        yield name,TAU*(p+x)/order+true[:,None],p,true,jitter


def moments(z):
    # Axes are trial, time, order. Operate on bounded blocks of observations.
    one = (z[:,:-1]**2*z[:,1:].conj()).mean(axis=1)
    two = (z[:,:-2]**4*z[:,2:].conj()).mean(axis=1)
    widths = np.maximum.reduce([abs((z**q).mean(axis=1)) for q in (1,2,4)])
    return one,two,widths


def scan(y,bounds=DIV):
    output = []
    for i,j in zip(bounds[:-1],bounds[1:]):
        z = np.exp(1j*y[:,i:j])
        # Each successive column has one higher integer power.
        p = np.cumprod(np.broadcast_to(z[...,None],z.shape+(16,)),axis=2)
        output.append(moments(p))
    one,two,width = np.stack(output,axis=1).transpose(0,2,1,3)
    axis = np.angle(one[:,0])
    c = np.exp(-1j*axis[:,None,:])
    a,b,w = (one*c).real,(two*c**3).real,width.real
    ok = (a>=.35)&(b>=.18)&(w<=.25)
    first = ok[:,0]
    pick = np.where(first.any(axis=1),first.argmax(axis=1)+1,0)
    live = np.where(np.take_along_axis(ok.all(axis=1),np.maximum(0,pick-1)[:,None],axis=1)[:,0],pick,0)
    return dict(pick=pick,live=live,count=first.sum(axis=1),axis=axis,one=a,two=b,width=w)


def wrap(x):
    return (x+.5)%1-.5


def evaluate(y,k,true,m,result):
    state = result["axis"][:,m-1]
    normal = np.angle(np.exp(1j*m*y[:,:TRAIN]).mean(axis=1))-np.pi
    paired = result["live"]==m
    out = dict(any_order=result["live"]>0,selected=result["pick"]==m,
               exact=paired,aliases=result["count"]>1,
               first=result["one"][:,:,m-1].min(axis=1),
               second=result["two"][:,:,m-1].min(axis=1))
    for label,arg in [("state",state),("center",normal),("oracle",m*true)]:
        off = wrap((arg-m*true)/TAU)
        x = (y[:,TRAIN:]-true[:,None])*(m/TAU)-off[:,None]
        read = np.floor(x).astype(int)%m
        diff = read-k[:,TRAIN:]
        ok = (diff==0).mean(axis=1)
        out[label] = ok
        if label!="oracle":
            out[label+"_error"] = abs(off)
        if label=="state":
            out["combined"] = paired&(ok>=.9)
            out["differences"] = (np.diff(diff,n=2,axis=1)%m==0).mean(axis=1)
    return out


def variance(m,sigma,length):
    v = (m*sigma)**2
    return -np.expm1(-5*v)/length+2*(length-1)*(np.exp(-7*v)-np.exp(-5*v))/(length*length)
