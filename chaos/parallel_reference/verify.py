"""Offline replay of every forecast on compact, held-out receiver measurements."""
import argparse
import json
import numpy as np
from read import HERE, records, TOTAL, TAIL, CHUNK
from fetch import DATES, FREQS, NROWS, CHUNKS
import reduction as red
import compare
import checks
import age


def compare_rows(file, rows):
    for old,new in zip(records(file),rows,strict=True):
        assert old.keys()==new.keys()
        for k,v in new.items():
            if isinstance(v,(float,np.floating)):
                np.testing.assert_allclose(float(old[k]),v,rtol=1.e-7,atol=1.e-8,err_msg=k)
            else:
                assert old[k]==str(v),(file,k,old[k],v)


def plan():
    assert red.hashes(red.FIXED)==json.loads((HERE/'lock.json').read_text())
    rows = records('ranges.csv')
    assert len(rows)==len(DATES)*len(FREQS)*CHUNKS+1
    assert int(rows[0]['start'])==TOTAL-TAIL
    intervals = []
    for row in rows:
        a,n = int(row['start']),int(row['bytes'])
        assert n in (CHUNK, TAIL) and 0<=a<a+n<=TOTAL and len(bytes.fromhex(row['sha256']))==32
        intervals.append((a,a+n))
    spans = sorted(intervals)
    assert all(b<=c for (a,b),(c,d) in zip(spans,spans[1:]))
    assert sum(b-a for a,b in intervals)==200008192
    times = records('times.csv')
    t = {day:np.array([float(r['utc_s']) for r in times if int(r['mjd'])==day]) for day in DATES}
    assert all(len(v)==NROWS and np.all(np.diff(v)>0) for v in t.values())
    compare_rows('times.csv', red.schedule(t))
    assert [sum(r['role']==s for r in times) for s in ('reserve','overlap','train','test')]==[128,8,188,188]
    expected = []
    keys = set()
    for r in records('groups.csv'):
        day,g = int(r['mjd']),int(r['group'])
        a,b = [red.group_ids(times,day,g,role) for role in ('train','test')]
        tc = t[day][a].mean()
        assert a[-1]<b[0] and a[0]>=64 and min(len(a),len(b))>=16
        assert int(r['train'])==len(a) and int(r['test'])==len(b)
        np.testing.assert_allclose(tc,float(r['origin_s']),atol=1e-10,rtol=0)
        expected.extend(dict(mjd=day,group=g,index=int(i),age_s=t[day][i]-tc) for i in b)
        keys.update(f'{day}_{g}_{freq}' for freq in FREQS)
    compare_rows('events.csv',expected)
    for day in DATES:
        included = [int(r['index']) for r in times if int(r['mjd'])==day and r['role'] in ('test','train')]
        assert np.min(np.diff(t[day][included]))>=.004001
        windows = [red.cut(day,s) for s in red.WINDOWS if s!='far_minus']
        idx = np.concatenate([np.arange(w.start,w.stop) for w in windows])
        assert len(np.unique(idx))==len(idx) and min(idx)>=0 and max(idx)<12500
    with np.load(HERE/'filters.npz',allow_pickle=False) as ff:
        assert set(ff.files)==keys and len(keys)==16
        for key in keys:
            assert ff[key].shape==(6,500)
            np.testing.assert_allclose(np.linalg.norm(ff[key],axis=-1),1)
    print('Local lock, 17 archive ranges, nonoverlapping samples and 16 filter banks checked.')


def arrays(file):
    with np.load(HERE/file,allow_pickle=False) as f:
        return {k:f[k] for k in f.files}


def compare_arrays(file,new):
    old = arrays(file)
    assert old.keys()==new.keys()
    for k in old:
        np.testing.assert_allclose(old[k],new[k],rtol=1e-7,atol=1e-8,err_msg=k)


def decisions():
    events = records('events.csv')
    m = arrays('observed.npz')
    controls = arrays('controls.npz')
    assert all(x.shape==(188,6,4) and np.isfinite(x).all() for x in m.values())
    results,phases,detail = compare.calculate(events,m)
    for file,rows in zip(('pairing.csv','phase.csv','pairs.csv'),(results,phases,detail)):
        compare_rows(file,rows)
    assert compare.decisions(results)==dict(near=True,far_plus=False,far_minus=False)
    assert [r['field'] for r in results if not r['mjd']]==[93,72,44,48,44]
    pairs,_,_ = compare.groupings(events)
    np.testing.assert_array_equal(np.sort(pairs.flatten()),np.arange(len(events)))
    # An assignment implementation independent of the difference formula.
    for model,x in m.items():
        a,b = x[:,0],x[:,2]
        i,j = pairs
        aligned = np.sum(abs(a[i]-b[i])**2+abs(a[j]-b[j])**2,axis=-1)
        swapped = np.sum(abs(a[i]-b[j])**2+abs(a[j]-b[i])**2,axis=-1)
        assert np.count_nonzero(aligned<swapped)==dict(field=72,flat=40,weighted=41)[model]
    # Explicit replay on real delayed projections. Linearity makes the result
    # independent of the chosen signs, even though no sign was sent on the sky.
    sign = np.random.default_rng(10855).choice([-1,1],(len(events),1))
    a,b = m['field'][:,0],m['field'][:,2]
    flipped = b*sign
    np.testing.assert_array_equal(abs(flipped),abs(b))
    read = np.sign(np.sum(a.conj()*flipped,axis=1).real)
    assert np.count_nonzero(read==sign[:,0])==142
    extra = checks.recheck(events,m['field'],controls)
    compare_rows('controls.csv',extra)
    assert [extra[0][k] for k in ('angle','shifted_two','nonadjacent','other_date','rigid')]==[75,51,69,55,46]
    compare_rows('ordinary.csv',checks.ordinary(events,m['field']))
    layout, ages = age.summarize(events,m['field'])
    compare_rows('layout.csv',layout)
    compare_rows('age.csv',ages)
    early = [r for r in ages if r['origin']=='last' and not r['mjd'] and 0<=r['start_s']<10]
    assert [r['groups'] for r in early]==[8,8]
    assert [sum(r[k] for r in early) for k in ('correct','pairs','positive','pulses')]==[45,64,97,131]
    print('Near window reproduced. Field 72/94, intensity 40/94 and 41/94, fixed sign 142/188.')
    print('All assignment and phase controls, 999 rotations and the ordinary-channel simulation replayed.')


def raw_replay():
    data = red.raw()
    times = red.schedule({day:t for day,(t,_) in data.items()})
    compare_rows('times.csv',times)
    filters, audit = red.train(data,times)
    compare_rows('groups.csv',audit)
    compare_arrays('filters.npz',filters)
    events, projections = red.project(data,times,filters,audit)
    compare_rows('events.csv',events)
    compare_arrays('observed.npz',projections)
    controls, rigid = checks.extract_controls(data)
    compare_rows('rigid.csv',rigid)
    compare_arrays('controls.npz',controls)
    print('Cached archive digests, data extraction, templates and voltage projections reproduced.')


if __name__=='__main__':
    args = argparse.ArgumentParser(description=__doc__)
    args.add_argument('--raw',action='store_true',help='also read the original cached ranges')
    opts = args.parse_args()
    plan()
    decisions()
    if opts.raw:
        raw_replay()
