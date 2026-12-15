"""Recheck Ma et al. candidates using the unscreened 2017 list of GBT hits."""
from read_archive import *
BASE=ROOT.parent/'network'
def matches():
    p=SCR/'cadences.npz'
    scans=pd.read_csv(BASE/'scans.csv')
    if not p.exists():
        ix=pd.read_csv(ROOT/'crosscheck.csv').other_scan.unique()
        chosen=np.isin(np.arange(len(scans)),ix)
        parts=[]
        for path in sorted((BASE/'reduced').glob('*.npz')):
            with np.load(path) as a:
                st=int(a['start'])
                freq=a['freq']
                j=np.arange(len(freq),dtype='i4')+st
                ix=np.searchsorted(scans.stop.to_numpy(),j,side='right')
                pick=chosen[ix]
                if not pick.any():continue
                parts.append(dict(scan=ix[pick],row=j[pick],freq=freq[pick],drift=a['drift'][pick],snr=a['snr'][pick]))
        data={name:np.concatenate([a[name] for a in parts]) for name in parts[0]}
        np.savez_compressed(p,**data)
    with np.load(p) as a:d=pd.DataFrame(dict(a))
    q=pd.read_csv(ROOT/'crosscheck.csv')
    assert all(len(d[d.scan==j])==scans.stop.iloc[j]-scans.start.iloc[j] for j in q.other_scan.unique())
    return q,d,scans
def atlas():
    q,d,m=matches()
    tracks=pd.read_csv(ROOT/'tracks.csv')
    out=[]
    for z in tracks.itertuples():
        r=q[(q.candidate==z.candidate)&(q.scan==z.scan)].iloc[0]
        u=d[d.scan==r.other_scan]
        f=z.center_MHz*1.e6+z.offset-z.slope*z.dt*8
        j=np.argmin(abs(u.freq.to_numpy()-f))
        row=u.iloc[j]
        out.append(dict(candidate=z.candidate,visit=z.scan//2+1,source=r.source,scan=r.other_scan,
           predicted=f,slope=z.slope,nearest_hz=int(row.freq),difference=row.freq-f,drift=row.drift,snr=row.snr))
    df=pd.DataFrame(out)
    df.to_csv(ROOT/'nearby.csv',index=False)
    print(df[df.visit==1].round(3).to_string(index=False))
    return q,d,m
if __name__=='__main__':atlas()
