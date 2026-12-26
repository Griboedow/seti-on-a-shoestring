"""Carry the Q2–3,6–7 forecast into Q10–17 unchanged."""
import sys
import numpy as np
import pandas as pd

from camera import ROOT, Fits, read, fetch, COLUMNS, image
from joint import targets, centers


def aligned(e,forecast):
    return (np.hypot(e['east']-forecast.east,e['north']-forecast.north)<=1.6 and
            1/1.4<=e['amplitude']/forecast.amplitude<=1.4)


def run(restore=False, extra=False):
    stage = "extra" if extra else "return"
    catalog = pd.read_csv(ROOT/f'{stage}_files.csv')
    rows,events,summary = [],[],[]
    for t in targets().itertuples():
        rng = np.random.default_rng([219429,t.kepid])
        archive = catalog[(catalog.kepid==t.kepid)&(catalog.status=='ok')]
        cameras,matched = {},set()
        for info in archive.itertuples():
            if restore:
                assert fetch(info.kepid,info.quarter)['sha256']==info.sha256
            row,p = read(info)
            rows.append(row)
            if p is None:
                continue
            p['inverse'] = np.linalg.inv(p['to_sky'])
            cameras[info.quarter] = (row,Fits(p))
            found,stats = cameras[info.quarter][1].search(row)
            row.update(stats)
            row['matches'] = 0
            for event in found.values():
                event['match'] = int(aligned(event,t))
                events.append(event)
                if event['match']:
                    row['matches'] += 1
                    matched.add(row['roll'])
        trials = 2048
        mask = np.zeros((trials,4),int)
        enroll = np.zeros(4,int)
        for roll in range(4):
            qlist = [q for q,(r,_) in cameras.items() if r['roll']==roll]
            if not qlist:
                continue
            enroll[roll] = 1
            qindex = rng.choice(qlist,trials)
            for q in qlist:
                row,bank = cameras[q]
                p = bank.p
                which = np.flatnonzero(qindex==q)
                idx = rng.integers(len(p['cadence']),size=len(which))
                xy = centers(p,idx,np.array([[t.east,t.north]]))
                signal = image(p['xy'],xy)*t.amplitude
                found,_ = bank.search(row,idx=idx,added=signal)
                for k,e in found.items():
                    mask[which[k],roll] = int(aligned(e,t))
        channels = set(r['channel'] for r,b in cameras.values())
        full = bool(all(enroll) and len(channels)>=4)
        summary.append(dict(kepid=t.kepid,quarters=len(cameras),rolls=enroll.sum(),
                            matching_rolls=len(matched),complete=full,
                            passed=int(len(matched)==4) if full else np.nan,
                            trials=trials,**{f'found{i}':mask[:,i].sum() if enroll[i] else np.nan
                                             for i in range(4)},
                            missed_all=(mask.sum(axis=1)==0).sum() if enroll.any() else np.nan,
                            recovered=mask.all(axis=1).sum() if full else np.nan))
    for name,table in [('coverage',pd.DataFrame(rows)),('images',pd.DataFrame(events,columns=COLUMNS+['match'])),
                       ('summary',pd.DataFrame(summary))]:
        table.to_csv(ROOT/f'{stage}_{name}.csv',index=False,float_format='%.10g')
    print(pd.DataFrame(summary).to_string(index=False))


if __name__ == '__main__':
    run('--restore' in sys.argv, '--extra' in sys.argv)
