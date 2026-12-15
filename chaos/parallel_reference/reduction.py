"""Chronological assignment of roles and fixed complex filters for each group."""
import json
from hashlib import sha256
import sys
import numpy as np
from read import HERE, archive, load, records, table, DT
from fetch import DATES, FREQS, CHUNKS, NROWS

WINDOWS = ('prompt','body','near','far_plus','far_minus','blank')
L = 500
SURVEY = ['design.md','protocol.md','read.py','fetch.py','ranges.csv','reduction.py','compare.py']
FIXED = SURVEY+['times.csv','filters.npz','groups.csv']


def raw():
    meta, _ = archive(offline=True)
    manifest = [dict(member='central directory',**meta)]
    data = {}
    for day in DATES:
        obs = [load(day, freq, CHUNKS, NROWS, offline=True) for freq in FREQS]
        for rows, t, x in obs:
            manifest.extend(rows)
            np.testing.assert_array_equal(t,obs[0][1])
        assert np.all(np.diff(t)>0)
        data[day] = t, np.stack([r[2] for r in obs],axis=1)
    assert records('ranges.csv') == [{k:str(v) for k,v in row.items()} for row in manifest]
    return data


def schedule(times):
    result = []
    for day, t in times.items():
        bad = np.zeros(len(t),dtype=bool)
        collision = np.diff(t)<.004001
        bad[:-1] |= collision
        bad[1:] |= collision
        for i, utc in enumerate(t):
            group = (i-64)//48 if i>=64 else -1
            role = 'reserve' if group<0 else ('train' if (i-64)%48<24 else 'test')
            if bad[i]:
                role = 'overlap'
            result.append(dict(mjd=day,index=i,utc_s=float(utc),group=group,role=role))
    return result


def group_ids(rows, day, group, role):
    return np.array([int(r['index']) for r in rows if int(r['mjd'])==day and
                     int(r['group'])==group and r['role']==role],dtype=int)


def cut(day, name):
    far = 2342 if day==58245 else 2570
    start = 1250+round(dict(zip(WINDOWS,[0,192,448,far,far,-352]))[name]/DT)
    return slice(start,start+L)


def windows(x,t,tc,day,freq):
    slope = (4.15 if day==58245 else 4.75)*freq/86400
    for name in WINDOWS:
        y = x[...,cut(day,name)].astype(np.complex128)
        if name.startswith('far'):
            rate = slope if name=='far_plus' else -slope
            y *= np.exp(-2j*np.pi*rate*(t-tc))[:,None,None]
        yield y


def train(data, rows):
    filters, audit = {}, []
    for day,(times,x) in data.items():
        for group in range(4):
            tr = group_ids(rows,day,group,'train')
            va = group_ids(rows,day,group,'test')
            if min(len(tr),len(va))<16:
                continue
            t = times[tr]
            tc = float(t.mean())
            audit.append(dict(mjd=day,group=group,train=len(tr),test=len(va),origin_s=tc,
                              train_span_s=float(np.ptp(t)),first_s=float(times[va[0]]-tc),
                              last_s=float(times[va[-1]]-tc)))
            for j,freq in enumerate(FREQS):
                out = []
                for k, y in enumerate(windows(x[tr,j],t,tc,day,freq)):
                    matrix = y.reshape(-1,L)
                    if k==0:
                        u = np.linalg.eigh(matrix@matrix.conj().T)[1][:,-1]
                        # Fix the common gauge for comparing independent reductions.
                        u = u*np.exp(-1j*np.angle(u[abs(u).argmax()]))
                    h = u.conj()@matrix
                    out.append(h/np.linalg.norm(h))
                filters[f'{day}_{group}_{freq}'] = np.stack(out)
    return filters, audit


def project(data, rows, filters, audit):
    events, fields, flat, weighted = [], [], [], []
    for r in audit:
        day, g, tc = int(r['mjd']),int(r['group']),float(r['origin_s'])
        times,x = data[day]
        va = group_ids(rows,day,g,'test')
        t = times[va]
        for i in va:
            events.append(dict(mjd=day,group=g,index=int(i),age_s=float(times[i]-tc)))
        values = np.empty((3,len(va),len(WINDOWS),len(FREQS),2),dtype=complex)
        for j,freq in enumerate(FREQS):
            h = filters[f'{day}_{g}_{freq}']
            for k, y in enumerate(windows(x[va,j],t,tc,day,freq)):
                power = abs(y)**2-1
                w = abs(h[k])**2
                values[0,:,k,j] = y@h[k].conj()
                values[1,:,k,j] = power.sum(axis=-1)/np.sqrt(L)
                values[2,:,k,j] = power@(w/np.linalg.norm(w))
        values = values.reshape(3,len(va),len(WINDOWS),4)
        fields.append(values[0])
        flat.append(values[1].real)
        weighted.append(values[2].real)
    return events, dict(field=np.concatenate(fields),flat=np.concatenate(flat),weighted=np.concatenate(weighted))


def hashes(files):
    return {f:sha256((HERE/f).read_bytes()).hexdigest() for f in files}


def freeze():
    data = raw()
    times = schedule({day:t for day,(t,_) in data.items()})
    filters, audit = train(data,times)
    table('times.csv',times)
    table('groups.csv',audit)
    np.savez_compressed(HERE/'filters.npz',**filters)
    path = HERE/'lock.json'
    if not path.exists():
        path.write_text(json.dumps(hashes(FIXED),indent=2)+'\n',encoding='utf8',newline='\n')
    assert json.loads(path.read_text()) == hashes(FIXED)
    print('Locked',len(audit),'groups',sum(r['train'] for r in audit),'training pulses')


def validate():
    assert json.loads((HERE/'lock.json').read_text()) == hashes(FIXED)
    with np.load(HERE/'filters.npz',allow_pickle=False) as f:
        events,measurements = project(raw(), records('times.csv'), f, records('groups.csv'))
    table('events.csv',events)
    np.savez_compressed(HERE/'observed.npz',**measurements)
    print('Projected',len(events),'pulses')


if __name__ == '__main__':
    if sys.argv[1:] == ['train']:
        freeze()
    elif sys.argv[1:] == ['validate']:
        validate()
    else:
        sys.exit('Use train or validate')
