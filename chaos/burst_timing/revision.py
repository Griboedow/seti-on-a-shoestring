"""Follow-up to a precise ambiguity in the original receiver, using a reserved third slot."""
from hashlib import sha256
import json
import sys
import numpy as np
from catalogue import HERE, SCR, read, table, stamp, DAY, SEC, MIRROR, download, window
from receiver import sample,BANK,TAU,tails
from study import locked

EXTRA=MIRROR.format('J/other/Nat/598.267')
BIND=('lock.json','extension.md','revision.py','new_trials.py','archive.csv')

def retrieve():
    SCR.mkdir(exist_ok=True)
    lines=download('archive.tsv',EXTRA).decode('utf-8').splitlines()
    times=np.array([stamp(r.split('\t')[2]) for r in lines if r.split('\t')[0].strip().isdigit()])
    assert len(times)==1652 and (np.diff(times)>0).all()
    rows=[]
    for day in np.unique(times//DAY):
        n=(times//DAY<day).sum()
        part=('L1','L2','L3')[int(3*n//len(times))]
        rows.append(window('FAST',part,times[times//DAY==day]))
    table('archive.csv',rows)
    return sha256(times.astype('<i8').tobytes()).hexdigest()

def extra():
    out={k:[] for k in ('L1','L2','L3')}
    for r in read('archive.csv'):
        times=np.fromstring(r['offsets_ns'],dtype='int64',sep=' ')/SEC
        out[r['part']].append((.0000864,times))
    return out

def components(r):
    # Circular nearest third, measured relative to the frozen origin.
    slot=np.floor(3*r+.5).astype(np.int64)%3
    c=np.cos(3*TAU*r)
    vals=np.stack([np.where(slot==j,c,0).mean(axis=-1) for j in range(3)])
    return vals,slot

def score(r):
    (a,b,c),_=components(r)
    return 2*(np.minimum(a,b)-np.maximum(c,0))

def train_three(s):
    models=[]
    for k in (2,1,0):
        v=s.coordinates(k)
        bank=np.empty((len(v),len(BANK)),dtype=complex)
        bank[:,0]=np.exp(3j*TAU*v*BANK[0])
        bank[:,1:]=np.exp(3j*TAU*v[:,None]/64)
        np.cumprod(bank,axis=1,out=bank)
        means=bank.mean(0)
        j=np.argmax(abs(means))
        p=(np.angle(means[j])/(3*TAU))%(1/3)
        w,_=components(BANK[j]*v-p)
        # Shift the weakest slot m to index 2 by making m+1 the new origin.
        phase=(p+(np.argmin(w)+1)/3)%1
        models.append(dict(k=k,f=float(BANK[j]),phase=float(phase),amplitude=float(abs(means[j]))))
    return models

def assess(s,models,rng,always=False):
    model=models[0]
    f,p=model['f'],model['phase']
    if not s.n:
        return dict(pairs=0,t=-2.,passes=False)
    r=f*s.coordinates(2)-p
    t=score(r)
    _,slots=components(r)
    n0,n1,n2=np.bincount(slots,minlength=3)
    ratio,lattice=[score(m['f']*s.coordinates(m['k'])-m['phase']) for m in models[1:]]
    reverse=score(f*(s.x[s.left]-2*s.x[s.left+1])-p)
    ok=s.n>=40 and t>=.12 and t>max(ratio,lattice,reverse) and min(n0,n1)>=s.n/4>=n2
    probs=(None,None)
    if ok or always:
        x=f*s.x
        y=np.broadcast_to(x,(999,len(x))).copy()
        for block in s.blocks:
            rng.permuted(y[:,block],axis=1,out=y[:,block])
        perm=score(y[:,s.left+1]-2*y[:,s.left]-p)
        y=np.floor(x)+rng.random(y.shape)
        cell=score(y[:,s.left+1]-2*y[:,s.left]-p)
        probs=tails(t,(perm,cell))
    return dict(pairs=s.n,t=float(t),slot0=int(n0),slot1=int(n1),forbidden=int(n2),
                ratio=float(ratio),lattice=float(lattice),backward=float(reverse),
                shuffle=probs[0],cell=probs[1],passes=bool(ok and max(probs)<=.005))

def hashes():
    return {f:sha256((HERE/f).read_bytes().replace(b'\r\n',b'\n')).hexdigest() for f in BIND}

def checked():
    locked()
    obj=json.loads((HERE/'revision.json').read_text(encoding='UTF-8'))
    assert obj['sha256']==hashes()
    return obj

if __name__=='__main__':
    if sys.argv[1:]==['train']:
        locked()
        raw=retrieve()
        s=sample(extra()['L1'])
        models=train_three(s)
        obj=dict(sha256=hashes(),url=EXTRA,integer_ns_hash=raw,models=models,
                 discovery=assess(s,models,np.random.default_rng(986)))
        (HERE/'revision.json').write_text(json.dumps(obj,indent=2)+'\n',encoding='UTF-8',newline='\n')
        print(obj['models'][0],obj['discovery'])
    elif sys.argv[1:]==['validate']:
        models=checked()['models']
        rows=[dict(part=k,**assess(sample(g),models,np.random.default_rng(773+j),True))
              for j,(k,g) in enumerate(extra().items()) if j>0]
        table('archival_check.csv',rows)
        print(rows)
    else:
        sys.exit('Use revision.py train or revision.py validate')
