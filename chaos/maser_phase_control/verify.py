"""Offline check of the spectral receiver and conditional stress tests."""
import argparse
from collections import Counter
import json
import numpy as np
from capture import (STAGES,FIELDS,HERE,OLD,AVG,NFFT,LENGTH,FREQ,records,pilot,
                     data,reduce,shift)
import study
import receiver as rx
import replay
from eligibility import audit


def check(old,new):
    assert old.keys()==new.keys()
    for k,v in new.items():
        if isinstance(v,(float,np.floating)):
            np.testing.assert_allclose(float(old[k]),v,rtol=3e-7,atol=2e-8,err_msg=k)
        else:
            assert str(old[k])==str(v),(k,old[k],v)


def check_table(name,rows):
    for old,new in zip(records(HERE/(name+'.csv')),rows,strict=True):
        check(old,new)


def verify_ranges():
    files = records(OLD/'files.csv')
    nbytes = 0
    assert len({r['id'] for r in files})==6 and len(np.unique(FREQ))==24
    for s in STAGES:
        for field in FIELDS:
            row, = [r for r in files if r['stage']==s and r['target']==field]
            blocks = records(OLD/f'{s}_{field}_ranges.csv')
            assert len(blocks)==128
            for i,r in enumerate(blocks):
                block = i//2+16
                ch = -1 if i%2==0 else 7
                n = LENGTH if ch==7 else 6400
                start = block*(6400+LENGTH*64)+(6400+7*LENGTH if ch==7 else 0)
                assert r['id']==row['id'] and len(bytes.fromhex(r['sha256']))==32
                assert (int(r['block']),int(r['channel']))==(block,ch)
                assert (int(r['first']),int(r['last']))==(start,start+n-1)
                if ch==-1:
                    assert int(r['packet'])==(int(row['seq'])*128+block)*16144
                nbytes += n
            delta = (int(row['seq'])-1)*128*LENGTH
            assert delta==shift(s)*AVG*NFFT
    assert nbytes==200835072


def algebra(d):
    x,y = np.moveaxis(d['example'][:,0],-1,0)
    def cross(a,b):
        return (a*b.conj()).reshape(-1,AVG,12).mean(axis=1)
    raw = cross(x,y)
    np.testing.assert_allclose(raw,d['cross'][:16,0],atol=1.e-10)
    rng = np.random.default_rng(746)
    # Different positive gains in all bins, two phase offsets and slopes per integration.
    a,b = rng.uniform(.3,2.,(2,16,12))
    phi = rng.uniform(-np.pi,np.pi,(2,16,1))+rng.normal(size=(2,16,1))*np.arange(12)
    gx,gy = np.repeat(np.stack([a,b])*np.exp(1j*phi),AVG,axis=1)
    rotated = cross(gx*x,gy*y)
    np.testing.assert_allclose(rx.three(raw),rx.three(rotated),atol=1.e-10)
    # Directly change one receptor in the four central bins. Check the sign.
    theta = rng.uniform(-.9,.9,(16,1))
    v = y.copy()
    v[:,4:8] *= np.exp(1j*np.repeat(theta,AVG,axis=0))
    np.testing.assert_allclose(abs(v),abs(y),atol=1.e-10)
    np.testing.assert_allclose(rx.three(cross(x,v)),rx.three(raw)*np.exp(2j*theta),atol=1.e-10)


def independent_angles(c0,c,s,m):
    def diff(a):
        lower,middle,upper = np.split(np.angle(a),3,axis=-1)
        return lower+upper-2*middle
    zero = diff(c0[:96].mean(axis=0))
    out = []
    for i in range(96 if s=='A' else 0,len(c)-15):
        if (i+shift(s)-m['origin'])%16:
            continue
        x = c[i:i+16]
        if m['method']=='long':
            x = x.mean(axis=0,keepdims=True)
        a = np.exp(1j*(diff(x)-zero))
        out.append([.5*np.angle(a[:,j::2].sum()) for j in (0,1)])
    return np.array(out)


def observation(raw):
    study.pin('plan.json',study.PLAN)
    study.pin('lock.json',study.LOCK)
    study.pin('challenge.json',replay.SETUP)
    verify_ranges()
    for s in STAGES:
        for f in FIELDS:
            d = data(s,f)
            assert d['cross'].shape==(1009,2,12) and np.isfinite(d['cross']).all()
            algebra(d)
            if raw:
                for k,v in reduce(s,f,offline=True).items():
                    np.testing.assert_allclose(d[k],v,rtol=2e-6,atol=1e-6)
    check_table('pilot',pilot(data('A','W3')))
    first = data('A','W3')['cross'][:,0]
    for m in json.loads((HERE/'forecast.json').read_text()):
        check(m,rx.forecast(first,m['method']))
        for s in STAGES:
            x = data(s,'W3')['cross'][:,0]
            direct = independent_angles(first,x,s,m)
            fit = rx.on_grid(x,rx.calibration(first),m['method'],s,m)
            np.testing.assert_allclose(fit,direct,atol=1.e-10)
    measured = study.results()
    for file,rows in measured.items():
        check_table(file,rows)
    assert all(r['qualified'] and not r['passed'] and r['minority']==0 for r in measured['scores'])
    assert [r['agree'] for r in measured['scores']]==[34,30,29,32,33,33]
    print('All six records, voltage phase identities, clock offsets and sky forecasts checked.')


def sensitivity(full):
    trials = records(HERE/'trials.csv')
    groups = {(int(r['trial']),r['arm'],r['method']):r for r in trials}
    assert len(trials)==len(groups)==replay.REPS*len(replay.ARMS)*2
    for (j,arm,method),row in groups.items():
        assert int(row['truth'])==j%16
        correct = row['origin']==row['truth']
        passed = all(int(row[s]) for s in STAGES)
        assert [int(row[k]) for k in ('accepted','clock','correct')]==[passed,correct,passed and correct]
        assert 0<=int(row['errors'])<=int(row['symbols'])
        if arm=='instrument' or (arm=='fast_map' and method=='short'):
            assert all(v==groups[j,'map',method][k] for k,v in row.items() if k!='arm')
    summary = replay.summary(trials)
    check_table('sensitivity',summary)
    assert [r['correct'] for r in summary if r['arm']=='map']==[64,63]
    assert [r['correct'] for r in summary if r['arm']=='half']==[0,0]
    assert [r['correct'] for r in summary if r['arm']=='eighty']==[27,24]
    assert [r['correct'] for r in summary if r['arm']=='fast_map']==[0,63]
    assert not any(r['accepted'] for r in summary if r['arm'] not in replay.TARGET)
    rows = audit()
    check_table('eligibility',rows)
    assert all(r['eligible']==(r['arm'] not in ('fast','fast_map')) for r in rows)
    n = 0
    for j in (range(replay.REPS) if full else [0,19,62]):
        for arm in replay.ARMS:
            for outcome in replay.trial(j,arm):
                check(groups[j,arm,outcome['method']],outcome)
                n += 1
    print('Recomputed all trial decisions and the coherence stress check. Replayed',n,'receiver runs.')


if __name__=='__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--raw',action='store_true',help='check all local original GUPPI byte ranges')
    args.add_argument('--all-trials',action='store_true',help='repeat all 1,664 receiver runs')
    opts = args.parse_args()
    observation(opts.raw)
    sensitivity(opts.all_trials)
