"""Receiver comparison conditional on unordered real pairs of giant-pulse tails."""
import numpy as np
from scipy.stats import binom
from read import HERE, records, table
from reduction import WINDOWS, DATES

SEED = 798341


def groupings(events):
    pairs, wrong, pulse_map = [], np.arange(len(events)), []
    for day in DATES:
        for g in range(4):
            q = [i for i,r in enumerate(events) if int(r['mjd'])==day and int(r['group'])==g]
            if not q:
                continue
            wrong[q] = np.roll(q,1)
            for i,j in zip(q[::2],q[1::2]):
                pairs.append((i,j))
                pulse_map.append(dict(mjd=day,group=g,first=int(events[i]['index']),second=int(events[j]['index'])))
    return np.array(pairs).T, wrong, pulse_map


def success(x):
    return ((x>0)+.5*(x==0)).astype(float)


def contribution(a,b):
    return np.sum(a.conj()*b,axis=-1)


def paired(a,b,pairs):
    i,j = pairs
    return success(contribution(a[i]-a[j],b[...,i,:]-b[...,j,:]).real)


def phase(a,b):
    z = contribution(a,b)
    norm = np.linalg.norm(a)*np.linalg.norm(b)
    return dict(pulses=len(z),positive=success(z.real).sum(),angle_deg=np.angle(z.sum(),deg=True),
                coherence=abs(z.sum())/norm,real=z.sum().real/norm)


def calculate(events,m):
    pairs, wrong, mapping = groupings(events)
    days = np.array([int(r['mjd']) for r in events])
    early = np.array([(int(r['index'])-64)%48<36 for r in events])
    models = {k:m[k] for k in ('field','flat','weighted')}
    models['magnitude'] = abs(models['field'])
    pairing, phases, detail = [],[],[]
    a = m['field'][:,0]
    strong = np.mean(abs(a)**2,axis=-1)>=4
    rng = np.random.default_rng(SEED)
    spins = np.exp(2j*np.pi*rng.random((999,len(events),1)))
    for k,name in enumerate(WINDOWS[1:],1):
        b = m['field'][:,k]
        wins = {key:paired(x[:,0],x[:,k],pairs) for key,x in models.items()}
        wins['shifted'] = paired(a,b[wrong],pairs)
        null = paired(a,b*spins,pairs)
        for j,r in enumerate(mapping):
            detail.append(dict(**r,window=name,**{model:score[j] for model,score in wins.items()}))
        for day in (0,*DATES):
            keep = (days==day) if day else np.ones(len(days),bool)
            q = keep[pairs[0]]
            values = {key:x[q] for key,x in wins.items()}
            field = values['field']
            n = len(field)
            total = field.sum()
            assert np.all((field==0)|(field==1))
            pairing.append(dict(window=name,mjd=day,pairs=n,**{key:x.sum() for key,x in values.items()},
                                beat_flat=int(np.sum(field>values['flat'])),lost_flat=int(np.sum(field<values['flat'])),
                                beat_weighted=int(np.sum(field>values['weighted'])),
                                lost_weighted=int(np.sum(field<values['weighted'])),
                                coin=binom.sf(total-1,n,.5),
                                spin_tail=(1+np.sum(null[:,q].sum(axis=1)>=total))/1000))
            subsets = {'all':keep, 'strong':keep&strong, 'weak':keep&~strong,
                       'early':keep&early, 'late':keep&~early}
            for label,idx in subsets.items():
                if np.any(idx):
                    phases.append(dict(window=name,mjd=day,subset=label,**phase(a[idx],b[idx])))
    return pairing,phases,detail


def decisions(rows):
    results = {(r['window'],int(r['mjd'])):r for r in rows}
    def rate(win,day,model='field'):
        row = results[win,day]
        return float(row[model])/int(row['pairs'])
    controls = rate('body',0)>=.60 and rate('blank',0)<.60
    return {w: controls and min(rate(w,d) for d in DATES)>=.60 and
            rate(w,0)-max(rate(w,0,m) for m in ['flat','weighted'])>=.10
            for w in ('near','far_plus','far_minus')}


if __name__ == '__main__':
    with np.load(HERE/'observed.npz',allow_pickle=False) as m:
        results, phases, details = calculate(records('events.csv'),m)
    table('pairing.csv',results)
    table('phase.csv',phases)
    table('pairs.csv',details)
    print(decisions(results))
    for row in results:
        print(row['window'],row['mjd'],*[row[k] for k in ('pairs','field','flat','weighted','magnitude','shifted','spin_tail')])
