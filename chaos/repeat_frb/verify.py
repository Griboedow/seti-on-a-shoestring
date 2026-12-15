"""Verify the compact data products and exercise both detectors. No network or raw files."""
import csv
from hashlib import sha256
import json
import numpy as np
from checks import read_epochs, trails, audit
from arrivals import GRID, phase, counts, gain, pick, trajectory, assess
from volts import L, W, contrast, mimic
from get import HERE, BLOCK, PULSES

def rows(name):
    with (HERE/(name+'.csv')).open() as f:
        return list(csv.DictReader(f))

def digest(*names):
    return sha256(b''.join((HERE/n).read_bytes() for n in names)).hexdigest()

def close(a,b):
    np.testing.assert_allclose(a,b,rtol=1e-6,atol=1e-7)

def fast():
    lock=json.loads((HERE/'frequency.json').read_text())
    assert digest('protocol.md','arrivals.py')==lock['plan']
    d,t,z=read_epochs()
    assert len(t)==31 and d==14 and [sum(map(len,x)) for x in (t[:d],t[d:])]==[683,597]
    assert all(len(v)==len(x)>=12 and np.all((np.diff(x)>=.1)&(np.diff(x)<=1800)) for x,v in zip(t,z))
    choice=pick(t[:d])
    assert len(GRID)==31130 and choice['bin']==lock['bin']==12205
    close(choice['freq'],lock['freq'])
    close(choice['train_power'],lock['train_power'])
    close([phase([x],lock['freq'])[0] for x in t],[float(r['power_at_frozen_freq']) for r in rows('epochs')])
    a,b=counts(z[:d]),counts(z[d:])
    assert a.ravel().tolist()==lock['counts']
    for r in rows('contexts'):
        ix=tuple(int(r[k]) for k in ['older','previous','next'])
        assert a[ix]==int(r['discovery']) and b[ix]==int(r['validation'])
    r=rows('fast')[0]
    assert int(r['merged_count'])==1329
    rng=np.random.default_rng(20261215)
    power,p,sim=assess(t[d:],lock['freq'],rng)
    close([power,p],[float(r['timing_power']),.444])
    close(sim,[float(u['timing_power']) for u in rows('nulls')])
    gr=[np.stack((np.arange(len(v)),v),axis=1) for v in z]
    value,q,shuffled,_,_=trajectory(gr,d,rng)
    close([value,q],[float(r['gain']),.446])
    close(shuffled,[float(u['gain']) for u in rows('nulls')])
    close([q,p],[float(r['p_gain']),float(r['p_timing'])])
    assert float(r['unmerged_gain'])<0
    close((1+sum(float(u['unmerged_gain'])>=float(r['unmerged_gain']) for u in rows('nulls')))/500,
          float(r['p_unmerged']))
    cut=max(0,sorted(shuffled)[-5])
    assert [sum(float(u['gain'])>cut for u in rows('lost_events') if float(u['loss'])==loss)
            for loss in (0,.15,.35)]==[100,91,43]
    assert all(r['selected_hz']==r['frequency'] and float(r['p'])==.002 for r in rows('clock'))
    for v in z:
        surrogate=trails(v,rng)
        assert sorted(zip(v[:-1],v[1:]))==sorted(zip(surrogate[:-1],surrogate[1:]))
    ctrl=np.array(list(audit(d,t,z,lock['freq'])))
    close(ctrl,[[float(v) for v in r.values()] for r in rows('diagnostics')])
    close((1+(ctrl>=[gain(a,b),power]).sum(0))/500,[.38,.516])

def voltages():
    lock=json.loads((HERE/'discovery.json').read_text())
    assert digest('protocol.md','volts.py','get.py')==lock['sha256']
    lag=lock['result']['lag']
    assert lag==480
    profiles=rows('lag_profiles')
    assert [int(r['samples']) for r in profiles]==L.tolist()
    controls=rows('controls')
    total=0
    results=rows('bursts')
    assert [int(r['burst']) for r in results]==list(PULSES)
    for r in results:
        k=r['burst']
        blobs=rows('slices_'+k)
        assert len(blobs)==26
        for blob in blobs:
            start=int(blob['file_offset'])
            length=int(blob['bytes'])
            assert len(bytes.fromhex(blob['sha256']))==32 and 0<=start<start+length<=BLOCK*128
            total+=length
        p=np.array([float(v[k]) for v in profiles])
        close(np.median(p),1)
        close(p[lag-L[0]],float(r['on']))
        assert L[np.argmax(p)]==int(r['own_best'])
        trials=[v for v in controls if v['burst']==k and float(v['copy_amplitude'])==0]
        assert len(trials)==32
        off=max(float(v['score']) for v in trials)
        random=max(float(v['scrambled_on']) for v in trials)
        close([off,random],[float(r['max_off']),float(r['max_scramble'])])
        assert float(r['z'])>=7 and int(r['lag'])==lag
        assert (float(r['on'])>max(off,random))==(r['passes']=='True')==(k=='1')
    assert total==119106560
    assert [sum(int(v['own_best'])==lag for v in controls if float(v['copy_amplitude'])==a)
            for a in (0,.01,.02,.04,.08)]==[0,81,160,160,160]
    diluted=rows('dilution')
    assert [sum(int(v['own_best'])==lag for v in diluted if float(v['copy_amplitude'])==a)
            for a in (0,.05,.1,.2,.4)]==[0,0,21,64,80]
    rng=np.random.default_rng(11)
    x=rng.normal(size=(24,W))+1j*rng.normal(size=(24,W))
    assert L[contrast(mimic(x,173,.1)).argmax()]==173

if __name__=='__main__':
    fast()
    voltages()
    print('OK | FAST 683+597, no transfer | GBT 1+4, 0 validation echoes | controls and injections checked')
