"""Find one time and period per star, then count distinct later cycles."""
import ctypes
from functools import lru_cache
import subprocess
import sys
import numpy as np
import pandas as pd

from extract import HERE, SCRATCH, DT

STEP = DT/3200
PERIODS = .75*np.exp(np.arange(1+int(np.log(16)/STEP))*STEP)
COLS = ['kepid','events','period','offset','count','gain','cycles','channels','forecast']


@lru_cache(maxsize=1)
def kernel():
    SCRATCH.mkdir(exist_ok=True)
    file = SCRATCH/'period.so'
    src = HERE/'period.cpp'
    if not file.exists() or file.stat().st_mtime<src.stat().st_mtime:
        subprocess.run(['c++','-std=c++17','-O3','-fPIC','-shared',str(src),'-o',str(file)],check=True)
    func = ctypes.CDLL(str(file)).scan
    ptr = np.ctypeslib.ndpointer(np.float64,ndim=1,flags='C_CONTIGUOUS')
    func.argtypes = [ptr,ctypes.c_int,ptr,ctypes.c_int,ctypes.c_double,ptr]
    func.restype = None
    return func


def window(times,periods=PERIODS):
    assert len(times) and len(periods)
    output = np.empty(5)
    kernel()(np.ascontiguousarray(times,dtype=float),len(times),
             np.ascontiguousarray(periods,dtype=float),len(periods),1.5*DT,output)
    return output


def fold(array,period,offset,width):
    u = (array[:,0]-100-offset)/period
    cycles = np.rint(u)
    ok = np.abs(u-cycles)*period<=width+1e-10
    return np.unique(cycles[ok]).size,np.unique(array[ok,2]).size


def choose(array):
    if len(array)<6:
        return dict(events=len(array),forecast=False)
    period,offset,count,gain,_ = window(array[:,0])
    cycles,channels = fold(array,period,offset,.75*DT)
    return dict(events=len(array),period=period,offset=offset,count=int(count),gain=gain,
                cycles=cycles,channels=channels,forecast=cycles>=6 and channels>=2)


def evaluate(late,pred,nstars,rng):
    if not pred['forecast']:
        return dict(votes=0,devices=0,rank=1.,passed=False)
    period,offset = pred['period'],pred['offset']
    votes,devices = fold(late,period,offset,DT)
    if votes<5 or devices<2:
        return dict(votes=votes,devices=devices,rank=1.,passed=False)
    # Shift whole quarter origins, converting the phase offset back to cycle
    # numbers relative to the original epoch. Distinct cycle counts use one
    # vote even when two exposures coincide with the shifted window.
    q,idx = np.unique(late[:,1],return_inverse=True)
    actual = (late[:,0]-100-offset)/period
    exceed = 0
    for first in range(0,19999,512):
        draws = rng.random((min(512,19999-first),len(q)))
        x = actual[None,:]-draws[:,idx]
        nearest = np.rint(x)
        keep = abs(x-nearest)*period<=DT+1e-10
        counts = keep.sum(axis=1)
        for i in np.flatnonzero(counts>=votes):
            exceed += np.unique(nearest[i,keep[i]]).size>=votes
    rank = (1+exceed)/20000
    return dict(votes=votes,devices=devices,rank=rank,passed=bool(rank*nstars<=.025))


def main(late):
    early = pd.read_csv(HERE/'early_events.csv')
    records = pd.read_csv(HERE/'early_coverage.csv')
    stars = sorted(set(records[records.status=='ok'].kepid))
    choices = []
    for k in stars:
        rows = early.loc[early.kepid==k,['time','quarter','channel']].to_numpy()
        choices.append(dict(kepid=k,**choose(rows)))
    frame = pd.DataFrame(choices,columns=COLS)
    text = frame.to_csv(index=False,float_format='%.16g')
    file = HERE/'forecast.csv'
    print(len(stars),'stars,',len(PERIODS),'trial periods when eligible,',frame.forecast.sum(),'forecasts')
    if not late:
        file.write_text(text)
        return
    assert file.read_text()==text
    last = pd.read_csv(HERE/'late_events.csv')
    rows = []
    for p in choices:
        k = p['kepid']
        arr = last.loc[last.kepid==k,['time','quarter','channel']].to_numpy()
        rows.append(dict(kepid=k,events=len(arr),forecast=p['forecast'],
                         **evaluate(arr,p,len(stars),np.random.default_rng([k,37]))))
    pd.DataFrame(rows).to_csv(HERE/'transfer.csv',index=False)


if __name__ == '__main__':
    main('--late' in sys.argv)
