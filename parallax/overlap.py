"""Intersect barycentric Gaia epochs with the early TESS full frame schedule."""
from gaia import ROOT,SCR,sys,json,retrieve
import numpy as np
import pandas as pd
from astropy.time import Time
sys.path.insert(0,str(ROOT.parent/'footprints'))
sys.path.insert(0,str(SCR/'lib'))
from orbit import orbit,C
from schedule import cached,TIMES
from tess_stars2px import tess_stars2px_function_entry as project

def save(d,k):
    d.to_csv(ROOT/k,index=False,lineterminator='\n',float_format='%.16g')

def read():
    d = pd.read_csv(retrieve(),dtype={'source_id':'int64'})
    assert d.source_id.is_unique and len(d)==89184, len(d)
    cols = list(d.columns[d.columns.get_loc('num_flares')+1:])
    def values(x):
        return [float(v) if v.strip() not in ('','null','NULL') else np.nan
                for v in x.strip('()').split(',')]
    for col in cols:
        d[col] = d[col].map(values)
    q = d.explode(cols,ignore_index=True)
    assert len(q)==d.num_flares.sum()==107654
    q[cols] = q[cols].astype(float)
    q['event'] = q.groupby('source_id').cumcount()
    return q.sort_values(['source_id','event']).reset_index(drop=True)

def find():
    d = read()
    timing = cached('sectorsq.txt',TIMES,reuse=True)
    spans = pd.read_csv(timing,comment='#')
    spans = spans[spans.Sector.between(1,19)].copy()
    for k,s in [('start','Start Time'),('end','End Time')]:
        spans[k] = Time(spans[s].to_list(),scale='utc',format='iso').tdb.jd-2457000.
    t = Time(2455197.5,d.flares_time.to_numpy(),scale='tcb',format='jd').tdb
    d['bjd'] = (t.jd1-2457000.)+t.jd2
    counts = dict(sources=d.source_id.nunique(),events=len(d))
    dt = (t.jyear-d.ref_epoch)/3.6e6
    d['ra_now'] = (d.ra+dt*d.pmra.fillna(0)/np.cos(np.radians(d.dec)))%360.
    d['dec_now'] = d.dec+dt*d.pmdec.fillna(0)
    d = d[d.bjd.between(spans.start.min()-.007,spans.end.max()+.007)].copy()
    a,b = np.radians(d[['ra_now','dec_now']].to_numpy().T)
    n = np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]
    trajectory = orbit()
    jd = d.bjd.to_numpy()
    t = jd
    for _ in range(3):
        t = jd-(trajectory(t)*n).sum(1)/C
    d['tdb'] = t
    results = []
    counts['during_exposure'] = 0
    for sec,g in spans.groupby('Sector'):
        idx = np.logical_or.reduce([d.tdb.between(r.start,r.end).to_numpy() for r in g.itertuples()])
        q = d[idx]
        counts['during_exposure'] += len(q)
        if not len(q):
            continue
        i,_,_,s,cam,ccd,x,y,_ = project(q.index.to_numpy(),q.ra_now.to_numpy(),q.dec_now.to_numpy(),
                                         trySector=int(sec),aberrate=False)
        good = (i>=0)&(s==sec)
        u = q.loc[i[good]].copy()
        u['sector'] = int(sec)
        u['camera'] = cam[good]
        u['ccd'] = ccd[good]
        u['column'] = x[good]
        u['row'] = y[good]
        results.append(u)
        print(sec,len(q),len(u),flush=True)
    u = pd.concat(results,ignore_index=True).sort_values(['source_id','event'])
    u['edge'] = np.minimum.reduce([u.column-44,2093-u.column,u.row,2049-u.row])
    counts['multiple_chips'] = int(u.duplicated(['source_id','event']).sum())
    if counts['multiple_chips']:
        print(u.loc[u.duplicated(['source_id','event'],keep=False),['source_id','sector','camera','ccd','edge']].head())
    u = u.sort_values('edge',ascending=False).drop_duplicates(['source_id','event']).copy()
    u['proxy'] = u.relative_flux_g*10**(-.4*(u.phot_rp_mean_mag-12))
    u = u.sort_values(['proxy','source_id'],ascending=[False,True])
    counts.update(on_silicon=len(u),positive_rp=int((u.relative_flux_rp>0).sum()))
    print(counts)
    print(u[['source_id','sector','phot_rp_mean_mag','relative_flux_g','relative_flux_rp','proxy']].head(6))
    save(u,'overlap.csv')
    (ROOT/'counts.json').write_text(json.dumps(counts,indent=2)+'\n',newline='\n')

if __name__ == '__main__':
    find()
