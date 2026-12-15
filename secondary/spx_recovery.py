"""Use each sky angle once for the faint-injection flux and position tests."""
import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parent


def run():
    m = pd.read_csv(ROOT/'mock_results.csv')
    loc = pd.read_csv(ROOT/'spx_location.csv')
    pos = loc[(loc.version=='primary')&loc.temp.isin([600,1000])].copy()
    rows = []
    for (rel,det,kind),g in m.groupby(['release','det','kind']):
        row = dict(release=rel,det=det,kind=kind,n=len(g),blank=g.blank.median())
        for label in ['free','forced','all_free']:
            v = g[label+'_error'].dropna()
            row[label+'_valid'] = len(v)
            row[label+'_ratio'] = g[label+'_ratio'].median()
            row[label+'_median'] = v.median()
            row[label+'_min'] = v.min()
            row[label+'_max'] = v.max()
        row.update(anchored=int(g.east.count()),east=g.east.median(),north=g.north.median())
        rows.append(row)
    stats = pd.DataFrame(rows)
    stats.to_csv(ROOT/'mock_summary.csv',index=False,float_format='%.9g')
    print(stats.round(4).to_string(index=False))
    rows = []
    for r in pos[pos.position!='moving'].itertuples():
        if not np.isfinite(r.shift_east):
            continue
        vector = np.array([r.shift_east,r.shift_north])
        direction = vector/np.linalg.norm(vector)
        observation = np.dot([r.med_east,r.med_north],direction)
        q = m[(m.release==r.release)&(m.det==r.det)].dropna(subset=['east','north'])
        variant = ('old' if r.position=='old' else 'near')+str(r.temp)
        row = dict(release=r.release,det=r.det,temp=r.temp,position=r.position,observed=observation,
                   predicted=np.linalg.norm(vector))
        for name,tag in [('none','none'),('co'+str(r.temp),'moving'),(variant,'shifted')]:
            values = q.loc[q.kind==name,['east','north']].to_numpy()@direction
            row[tag+'_n'] = len(values)
            if len(values):
                row[tag+'_median'] = np.median(values)
                row[tag+'_le'] = int((values<=observation).sum())
                row[tag+'_min'] = values.min()
                row[tag+'_max'] = values.max()
        rows.append(row)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT/'mock_location.csv',index=False,float_format='%.9g')
    print(df.round(4).to_string(index=False))


if __name__ == '__main__':
    run()
