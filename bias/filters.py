"""Paired local filters and a transit-mask diagnostic on a regular cadence grid."""
from pathlib import Path
import os
import sys

for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS','OMP_NUM_THREADS',
            'BLIS_NUM_THREADS','VECLIB_MAXIMUM_THREADS'):
    os.environ[key] = '1'
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
RELAY = HERE.parent/'relay'
SCR = HERE/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(RELAY))
import model as old
import survey as original
import numpy as np
import pandas as pd

HALF = 24
WIDTH = 2*HALF+1
MIN = 7
DAY = old.CADENCE
X = np.arange(-HALF,HALF+1,dtype=float)
KEY = ['kic','src','dst']
FIELD = 'PDCSAP_FLUX'


def original_mask(q):
    """Reconstruct the original quality cuts without any transit veto."""
    with np.load(old.SCR/str(q.kic)/f'q{q.number:02d}.npz') as raw:
        index = raw['CADENCENO']
        available = np.zeros(len(q.t),bool)
        available[index-index[0]] = np.isfinite(raw['TIME'])
    available &= ((q.fields['SAP_QUALITY']==0)&np.isfinite(q.fields['SAP_FLUX'])
                  &np.isfinite(q.fields[FIELD]))
    check = available.copy()
    for r in old.MASK[old.MASK.kepid==q.kic].itertuples():
        dist = abs((q.t-r.koi_time0bk+.5*r.koi_period)%r.koi_period-.5*r.koi_period)
        check &= dist>r.koi_duration/24+DAY
    assert np.array_equal(q.good,check)
    return available


def median(y,good):
    return pd.Series(np.where(good,y,np.nan)).rolling(WIDTH,center=True,min_periods=MIN).median().to_numpy()


def line(y,good):
    """Least squares level with the design origin at each tested cadence."""
    # Subtract a constant for numerical conditioning only. Invalid raw values
    # are replaced after masking. In particular there is no flux interpolation.
    c = np.median(y[good]) if np.any(good) else 0.
    b = np.where(good,y-c,0.)
    def dot(v,w):
        return np.correlate(np.pad(v,HALF),w,mode='valid')
    n = dot(good.astype(float),np.ones(WIDTH))
    s = dot(good.astype(float),X)
    t = dot(good.astype(float),X*X)
    determinant = n*t-s*s
    assert np.all(determinant[n>=MIN]>0)
    return c+np.divide(t*dot(b,np.ones(WIDTH))-s*dot(b,X),determinant,
                       out=np.full_like(b,np.nan,dtype=float),where=n>=MIN)


def normalize(resid,good):
    use = np.isfinite(resid)
    empty = (np.full_like(resid,np.nan),np.nan)
    if good.sum()<16 or use.sum()<12:
        return empty
    v = resid[use]
    scale = 1.4826*np.median(abs(v-np.median(v)))
    if not np.isfinite(scale) or scale<=0:
        return empty
    return np.clip(resid/scale,-5.,5.),scale


def paired(q,extra=None):
    y = q.fields[FIELD].copy()
    if extra is not None:
        y += extra
    m = median(y,q.good)
    l = line(y,q.good)
    dm = np.where(q.good,y-m,np.nan)
    dl = np.where(q.good,y-l,np.nan)
    f,s = old.residual(q,extra=extra)
    check,sc = normalize(dm,q.good)
    g,u = normalize(dl,q.good)
    assert np.isclose(sc,s,equal_nan=True) and np.allclose(f,check,equal_nan=True)
    if not np.array_equal(np.isfinite(f),np.isfinite(g)):
        raise ValueError(f'Unequal filter support at {q.kic}, Q{q.number}')
    return f,g,s,u,m,l


def centers(mask):
    """Median cadence index of each window, without sorting the flux."""
    i = np.arange(len(mask))
    loc = np.flatnonzero(mask)
    if not len(loc):
        return np.full(len(i),np.nan)
    lo = np.searchsorted(loc,i-HALF)
    hi = np.searchsorted(loc,i+HALF+1)
    ok = hi-lo>=MIN
    r = np.full(len(mask),np.nan)
    mid = (lo+hi)[ok]
    r[ok] = .5*(loc[(mid-1)//2]+loc[mid//2])
    return r


def shoulders(y,good):
    """A slope derived only from points outside the central 49-slot window."""
    n = len(y)
    def medians(v):
        values = np.pad(np.where(good,v,np.nan),48,constant_values=np.nan)
        med = pd.Series(values).rolling(24,min_periods=MIN).median().to_numpy()
        return med[23:n+23],med[96:n+96]
    before,after = medians(y)
    left,right = medians(np.arange(n))
    return (after-before)/(right-left)


def diagnostics(q,paired_data):
    f,g,scale,_,med,lin = paired_data
    use = np.isfinite(f)
    original_good = original_mask(q)
    off = centers(original_good)-centers(q.good)
    assert np.all(np.isfinite(off[use]))
    y = q.fields[FIELD]
    idx = np.arange(len(y))
    # Never use the actual transit flux in this diagnostic baseline.
    bridge = np.full(len(y),np.nan)
    if np.any(q.good):
        interp = np.interp(idx,idx[q.good],y[q.good],left=np.nan,right=np.nan)
        bridge = median(interp,original_good)
    slope = shoulders(y,q.good)
    shift_slope = np.roll(slope,len(y)//2)
    return dict(valid=use,offset=off,pred=off*slope/scale,
                shifted=off*shift_slope/scale,delta=(lin-med)/scale,bridge=(bridge-med)/scale)


def cadence_rows(kic,records):
    """Pooled counts within a host. Each direct opportunity is counted once."""
    if not records:
        return []
    d = {col:np.concatenate([r[col][r['valid']] for r in records]) for col in records[0]}
    rows = []
    for event in [True,False]:
        sel = d['event']==event
        ok = sel&np.isfinite(d['pred'])
        row = dict(kic=kic,sample='direct' if event else 'other',n=int(sel.sum()),
                   altered=int(np.sum(sel&(d['offset']!=0.))),
                   plus2=int(np.sum(sel&(d['offset']>=2.))),minus2=int(np.sum(sel&(d['offset']<=-2.))),
                   has_slope=int(ok.sum()))
        for label,sign in [('up',1),('down',-1)]:
            b = ok&(d['pred']*sign>=.1)
            row[label+'_n'] = int(b.sum())
            for name in ['delta','bridge']:
                take = b&np.isfinite(d[name])&np.isfinite(d['shifted'])&(d['shifted']!=0.)
                col = label+'_'+name
                val = d[name][take]
                obs = np.sign(val)
                control = np.sign(d['shifted'][take])
                row[col+'_n'] = len(val)
                row[col+'_agree'] = float((.5+.5*obs*sign).sum())
                row[col+'_null'] = float((.5+.5*obs*control).sum())
                row[col+'_median'] = float(np.median(val)) if len(val) else None
        rows.append(row)
    return rows
