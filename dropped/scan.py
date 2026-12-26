"""Score candidate images and conditional insertions by quarter."""
import sys
import numpy as np
import pandas as pd

from acquire import ROOT
from pixels import DT, PHASES, closest, read, measure

EVENT = ['kepid','quarter','channel','test','cadence','time','orbit','phase','score',
         'cleaned','share','weak','amplitude','corrected_amplitude','cosine','match']


def accepted(test, m):
    if test == 'outside':
        return m['good']
    return (m['good'] & (m['amplitude'] >= .75) & (m['amplitude'] <= 1.25)
            & (m['corrected_amplitude'] <= .5))


def observed(row, p, test, idx, clean, template):
    flagged = (p['quality'][idx] & 128) != 0
    use = idx[flagged]
    m = measure(clean[flagged], p['removed'][use], template[flagged], p['noise'])
    match = accepted(test, m)
    row[test+'_n'] = len(idx)
    row[test+'_flag'] = len(use)
    for k in ['power','split','consistent','good']:
        row[test+'_'+k] = int(m[k].sum())
    row[test+'_match'] = int(match.sum())
    row[test+'_left8'] = int(np.sum(match & (m['cleaned'] >= 8)))
    events = []
    for i in np.flatnonzero(m['good']):
        j = use[i]
        t = p['t'][j]
        events.append(dict(kepid=row['kepid'], quarter=row['quarter'], channel=row['channel'],
                           test=test, cadence=p['cadence'][j], time=t, orbit=p['orbit'][j],
                           phase=((t-p['epoch'])/p['period'])%1, match=int(match[i]),
                           **{k: m[k][i] for k in EVENT[8:-1]}))
    return events


def artificial(row, p, test, phase, idx, clean, template):
    # Require no existing correction in the optimal pixels.
    ok = ((p['quality'][idx] & 128) == 0) & ~(p['removed'][idx] != 0).any(axis=1)
    if test == 'center':
        ok &= p['orbit'][idx] % 5 == 0
    source = p['source']
    shape = source / source.sum()
    core = np.argmax(source)
    t = p['t'][idx[ok]]
    out = []
    for level in ([.005, .02, .10] if test == 'outside' else [1.]):
        light = (np.full(ok.sum(), source.sum()*level) if test == 'outside'
                 else template[ok].sum(axis=1))
        pulse = light[:, None] * shape
        for model in ('partial', 'particle', 'complete'):
            left = np.zeros_like(pulse)
            removed = np.zeros_like(pulse)
            if model == 'partial':
                left[:] = pulse
                left[:, core] = 0
                removed[:, core] = pulse[:, core]
            if model == 'particle':
                removed[:, core] = light
            if model == 'complete':
                removed[:] = pulse
            m = measure(clean[ok]+left, removed, template[ok], p['noise'])
            hits = accepted(test, m)
            # Counts suffice because two nearest-cadence errors sum to at most one cadence.
            out.append(dict(kepid=row['kepid'], quarter=row['quarter'], channel=row['channel'],
                            model=model, test=test, phase=phase, level=level,
                            trials=len(t), hits=int(hits.sum())))
    return out


def score_quarter(row, p):
    out = p['outside']
    center = p['central']
    period, epoch = p['period'], p['epoch']
    temp = p['templates'][1-p['orbit'] % 2]
    restored_base = p['transit'] + temp[center]
    events = observed(row, p, 'outside', out, p['diff'], temp[out])
    events += observed(row, p, 'center', center, restored_base, temp[center])
    ref = closest(out, p['t'], epoch, period, .5, .2*p['duration'])
    events += observed(row, p, 'opposite', out[ref], p['diff'][ref], temp[out[ref]])
    simulated = artificial(row, p, 'center', 0., center, restored_base, temp[center])
    for phase in PHASES:
        which = closest(out, p['t'], epoch, period, phase, .5*DT)
        simulated += artificial(row, p, 'outside', phase, out[which], p['diff'][which],
                                temp[out[which]])
    return events, simulated


def reduce_files(files, stage, destination=ROOT):
    hosts = pd.read_csv(ROOT/'hosts.csv').set_index('kepid', drop=False)
    rows, events, simulations = [], [], []
    for info in files[files.status == 'ok'].itertuples():
        row, data = read(hosts.loc[info.kepid], info)
        if data is not None:
            e, s = score_quarter(row, data)
            events.extend(e)
            simulations.extend(s)
        rows.append(row)
        if len(rows) % 100 == 0:
            print(stage, len(rows), 'events', len(events), flush=True)
    stats = pd.DataFrame(rows)
    e = pd.DataFrame(events, columns=EVENT)
    s = pd.DataFrame(simulations)
    print(stats.status.value_counts(), e.groupby('test').match.sum())
    for name, table in [('coverage', stats), ('events', e), ('injections', s)]:
        ext = '.csv.gz' if name == 'injections' else '.csv'
        kwargs = dict(compression=dict(method='gzip',mtime=0)) if name == 'injections' else {}
        table.to_csv(destination/f'{stage}_{name}{ext}', index=False, float_format='%.13g', **kwargs)
    return stats, e, s


if __name__ == '__main__':
    phase = 'late' if '--late' in sys.argv else 'early'
    reduce_files(pd.read_csv(ROOT/f'{phase}_files.csv'), phase)
