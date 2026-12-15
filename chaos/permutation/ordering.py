"""Order-only codes from inverse branches and a direct pivot placement."""
from functools import lru_cache
import hashlib
import json
from pathlib import Path
import sys

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"paired_pulses"))
import words
sys.path.pop(0)
POW = 1 << np.arange(6,-1,-1)
BITS = ((np.arange(128)[:,None] & POW) != 0)
RULES = ["map","digital"]
FAMILIES = RULES + ["random","pivot"]
SECTIONS = "ABC"
I,J = np.triu_indices(7,1)


def pin(create=False):
    names = ["protocol.md","ordering.py","reader.py","channel.py",
             "../paired_pulses/words_lock.json","../paired_pulses/audit.json"]
    rec = {p:hashlib.sha256((HERE/p).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for p in names}
    path = HERE/"plan.json"
    if create and not path.exists():
        path.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(path.read_text()) == rec


def source():
    pin()
    words.pin()
    return words.source()[0]


def save(name,df,create=False):
    path = HERE/(name+".csv")
    if create and not path.exists():
        df.to_csv(path,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(path),check_dtype=False,
                                  check_exact=False,rtol=1.e-8,atol=1.e-8)
    return df


def ordinal(x):
    return np.argsort(np.argsort(x,axis=-1,kind="stable"),axis=-1,kind="stable")


def states():
    # 256 equally spaced integer units represent every inverse branch exactly.
    x = np.empty((128,8),int)
    x[:,7] = 128
    for j in range(6,-1,-1):
        t = x[:,j+1]//2
        x[:,j] = np.where(BITS[:,j],256-t,t)
    assert np.min(np.diff(np.sort(x,axis=1),axis=1))>0
    np.testing.assert_array_equal(x[:,1:],2*np.minimum(x[:,:-1],256-x[:,:-1]))
    return x


CODES = {"map":ordinal(states()),
         "digital":ordinal(np.column_stack((BITS*8+np.arange(7),np.full(128,7))))}


def span(section,phase):
    lo = (phase-section*1300)%8
    return slice(lo,lo+((1300-lo)//8)*8)


def blocks(d,section,phase):
    return d[section,span(section,phase)].reshape(-1,8,2)


def arrange(x,rank,by=1):
    ix = np.argsort(x[:,:,by],axis=1,kind="stable")
    return np.take_along_axis(x,np.take_along_axis(ix,rank,axis=1)[:,:,None],axis=1)


def replay(x,idx):
    # Draw all messages first, then the two controls. Origins are never optimized here.
    rng = np.random.default_rng(84120+idx)
    group = [blocks(x,j,0) for j in range(3)]
    msg = [rng.integers(128,size=len(b)) for b in group]
    for family in FAMILIES:
        y = x.copy()
        for j,b in enumerate(group):
            if family in CODES:
                ranks = CODES[family][msg[j]]
            elif family=="random":
                ranks = ordinal(rng.random((len(b),8)))
            else:
                keys = rng.random((len(b),7)) + BITS[msg[j]]*2
                ranks = ordinal(np.column_stack((keys,np.full(len(b),1.5))))
            z = arrange(b,ranks)
            np.testing.assert_array_equal(np.sort(z,axis=1),np.sort(b,axis=1))
            y[j,span(j,0)] = z.reshape(-1,2)
        yield family,y


@lru_cache(maxsize=2)
def shuffles(n):
    rng = np.random.default_rng(74123)
    order = np.argsort(rng.random((199,n,7)),axis=2)
    return np.concatenate([order,np.full((199,n,1),7,int)],axis=2)


if __name__=="__main__":
    pin(create="--lock" in sys.argv)
