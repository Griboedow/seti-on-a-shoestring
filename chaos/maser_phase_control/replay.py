"""Held clock transfer on measured backgrounds with artificial rotations."""
from functools import lru_cache
import numpy as np
from capture import HERE, STAGES, FIELDS, data, shift, write
from receiver import PILOT, W, SCALE, RECEIVERS, forecast, inspect, calibration, location
from study import inputs, pin, LOCK

ARMS = ('map','half','eighty','scrambled','binary','mimic','timer','smooth','leakage',
        'common','fast','fast_map','instrument')
TARGET = ('map','half','eighty','fast_map','instrument')
REPS = 64
SETUP = ['lock.json','replay.md','replay.py',*[f'{s}_{f}.npz' for s in STAGES for f in FIELDS]]


@lru_cache(maxsize=1)
def background():
    src,info = inputs()
    assert all(r['qualified'] for r in info if r['field']=='W3')
    yy = {s:data(s,'W3')['yy'] for s in STAGES}
    return src,yy,[calibration(c) for c in src['A']]


def signal(n,rng,arm):
    first = -np.cos(np.pi*rng.random())
    x = np.empty(n)
    x[0] = first
    for j in range(1,n):
        x[j] = 1-2*x[j-1]*x[j-1]
    if arm=='scrambled':
        x = -np.cos(np.pi*rng.random(n))
    if arm=='binary':
        x = np.sign(x)
    if arm=='timer':
        x = (-1.)**np.arange(n)
    if arm=='mimic':
        signs = rng.choice([-1,1],n+1)
        w = (rng.random(n)+(signs[1:]<0))/2
        x = np.sin(np.pi*w/2)*signs[:-1]
    return x


def modify(j,arm,s,source,yy):
    sid = STAGES.index(s)
    rng = np.random.default_rng([91520,j,sid])
    x,y,off = source
    n = len(x)
    pos = np.arange(n)
    cell = (pos+shift(s)-j%W)//W
    cell -= cell[0]
    state = signal(1+cell[-1],rng,arm)[cell]
    theta = SCALE*state
    out = x.copy()
    guard = y.copy()
    begin = PILOT if s=='A' else 0
    use = slice(begin,None)
    if arm in ('fast','fast_map'):
        # The same time-varying receiver applies to both W3 frequency windows.
        phase = rng.uniform(-np.pi,np.pi,size=(n,1))
        slope = rng.uniform(-.01,.01,size=(n,1))
        gain = rng.uniform(.7,1.3,size=(n,1))
        for d,r in [(0,out),(-128,guard)]:
            angle = phase+slope*(np.arange(12)-5.5+d)
            r[use] *= (gain*np.exp(-1j*angle))[use]
    if arm=='common':
        out[use] *= np.exp(-1j*theta[use,None])
    elif arm=='leakage':
        out[use] += .15*np.exp(1j*theta[use,None])*yy[use]
    elif arm=='smooth':
        v = SCALE*np.sin(2*np.pi*pos/(7.25*W)+rng.uniform(0,2*np.pi))
        out[use,4:8] *= np.exp(-1j*v[use,None])
    elif arm!='fast':
        f = {'half':.5,'eighty':.8}.get(arm,1.)
        out[use,4:8] *= ((1-f)+f*np.exp(-1j*theta[use,None]))
    return (out,guard,off),state


def trial(j,arm):
    src,yy,zeros = background()
    modified = {s:modify(j,arm,s,src[s],yy[s]) for s in STAGES}
    output = []
    for method in RECEIVERS:
        model = forecast(modified['A'][0][0],method)
        hits = {}
        errors = total = 0
        for s in STAGES:
            d,state = modified[s]
            r,_,a = inspect(s,model,d,zeros,True)
            hits[s] = int(r['passed'])
            if s!='A' and arm in TARGET:
                mid = location(s,model)+np.arange(len(a))*W+W//2
                received = np.exp(2j*a).sum(axis=1).imag>0
                errors += int(np.sum(received!=(state[mid]>0)))
                total += len(a)
        passed = all(hits.values())
        exact = model['origin']==j%W
        output.append(dict(trial=j,arm=arm,method=method,truth=j%W,origin=model['origin'],
                           **hits,accepted=int(passed),clock=int(exact),correct=int(exact and passed),
                           errors=errors,symbols=total))
    return output


def summary(rows):
    out = []
    for arm in ARMS:
        for method in RECEIVERS:
            part = [r for r in rows if r['method']==method and r['arm']==arm]
            def count(key,only_exact=False):
                return sum(int(r[key]) for r in part if not only_exact or int(r['clock']))
            out.append(dict(arm=arm,method=method,n=len(part),
                            **{k:count(k) for k in ('A','B','C','accepted','clock','correct','errors','symbols')},
                            exact_errors=count('errors',True),exact_symbols=count('symbols',True)))
    return out


if __name__=='__main__':
    pin('lock.json',LOCK)
    pin('challenge.json',SETUP,True)
    rows = [r for j in range(REPS) for a in ARMS for r in trial(j,a)]
    write('trials.csv',rows)
    write('sensitivity.csv',summary(rows))
    for r in summary(rows):
        print(r['arm'],r['method'],r['accepted'],r['clock'],r['correct'],r['errors'],r['symbols'])
