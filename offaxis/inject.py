"""Insert an equal fluence at fixed sky positions in four Kepler orientations."""
from collections import defaultdict
import numpy as np
import pandas as pd

from camera import Fits, ROOT, fields, image, read
from repeat import select

N = 128
LEVELS = [25,100,400]
PROFILES = ['round','elongated','pixel','track']


def pattern(p,xy,profile,axes):
    if profile=='round':
        return image(p['xy'],xy)
    if profile=='elongated':
        return image(p['xy'],xy,.44,.65)
    diff = np.abs(np.rint(xy)[:,None]-p['xy'][None])
    center = (diff.sum(axis=2)==0)
    if profile=='pixel':
        return center.astype(float)
    side = (diff==axes[:,None]).all(axis=2)
    return .6*center+.2*side


def trials(kic,metadata,real):
    rng = np.random.default_rng([260917,kic])
    r = np.sqrt(rng.uniform(6**2,24**2,N))
    a = rng.uniform(-np.pi,np.pi,N)
    sky = np.column_stack((r*np.cos(a),r*np.sin(a)))
    results = defaultdict(list)
    for roll,group in metadata.groupby((metadata.quarter-2)%4):
        chosen = rng.choice(group.quarter.to_numpy(),N)
        for info in group.itertuples():
            row,p = read(info)
            assert p is not None
            bank = Fits(p)
            indices = np.flatnonzero(chosen==info.quarter)
            ids = rng.integers(len(p['cadence']),size=len(indices))
            xy = sky[indices]@np.linalg.inv(p['to_sky']).T + p['origin'] + p['motion'][ids]
            axes = np.eye(2)[rng.integers(2,size=len(ids))]
            for profile in PROFILES:
                signal = pattern(p,xy,profile,axes)
                geom = signal.sum(axis=1)>=.55
                for level in LEVELS:
                    found,_ = bank.search(row,idx=ids,added=signal*level)
                    for j,i in enumerate(indices):
                        e = found.get(j)
                        located = bool(e and np.linalg.norm(sky[i]-[e['east'],e['north']])<=1.6)
                        results[profile,level,i].append((bool(geom[j]),e,located))
    out = []
    for (profile,level,i),items in sorted(results.items()):
        g = [item[0] for item in items]
        loc = [item[2] for item in items]
        clean = won = False
        if all(loc):
            a,b,c,d = [item[1] for item in items]
            sep = np.hypot(a['east']-b['east'],a['north']-b['north'])
            norm = np.sqrt(a['amplitude']*b['amplitude'])
            x,y = (a['east']+b['east'])/2,(a['north']+b['north'])/2
            clean = (sep<=1.6 and 1/1.4<=a['amplitude']/b['amplitude']<=1.4
                     and all(np.hypot(e['east']-x,e['north']-y)<=1.6
                             and 1/1.4<=e['amplitude']/norm<=1.4 for e in [c,d])
                     and len({e['channel'] for e in [a,b,c,d]})==4)
            if clean:
                # The two true images must win even against mixed real/artificial pairs.
                old = real[~real.cadence.isin([a['cadence'],b['cadence']])]
                pred = select(pd.concat([old,pd.DataFrame([a,b])],ignore_index=True))
                won = bool(pred and pred['cad0']==a['cadence'] and pred['cad1']==b['cadence'])
        out.append(dict(kepid=kic,profile=profile,level=level,trial=i,east=sky[i,0],north=sky[i,1],
                        visible=sum(g),detected=sum(loc),full=int(all(g)),all_hits=int(all(loc)),
                        matched=int(clean),selected=int(won)))
    return out


def main():
    coverage = pd.concat([pd.read_csv(ROOT/f'{stage}_coverage.csv') for stage in ('early','late')])
    eligible = coverage[coverage.status=='ok']
    meta = pd.concat([fields(False),fields(True)]).merge(eligible[['kepid','quarter']],on=['kepid','quarter'])
    real = pd.read_csv(ROOT/'early_images.csv.gz')
    rows = []
    for k,g in meta.groupby('kepid'):
        if g.quarter.mod(4).nunique()<4:
            continue
        rows.extend(trials(k,g,real[(real.kepid==k)&(real.sign==1)]))
        if len(rows)%(10*N*len(LEVELS)*len(PROFILES))==0:
            print(len(rows),'placements',flush=True)
    table = pd.DataFrame(rows)
    table.to_csv(ROOT/'trials.csv.gz',index=False,float_format='%.8g',
                 compression=dict(method='gzip',mtime=0))
    counts = table.groupby(['profile','level']).agg(trials=('trial','size'),visible=('visible','sum'),
                 detected=('detected','sum'),full=('full','sum'),all_hits=('all_hits','sum'),
                 matched=('matched','sum'),selected=('selected','sum'))
    counts.to_csv(ROOT/'recovery.csv')
    print(counts.to_string())


if __name__ == '__main__':
    main()
