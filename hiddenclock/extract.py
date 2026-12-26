"""Form a sparse Kepler series for pulses with nearly silent corrected images."""
from pathlib import Path
import hashlib
import sys
import numpy as np
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SCRATCH = HERE/'scratch'
DROPPED = HERE.parent/'dropped'
sys.path.insert(0,str(DROPPED))
from acquire import path,fetch
from pixels import DT, outside, unit

FIELDS = ['kepid','quarter','channel','cadence','time','clean','restored','cosine','removed']


def flags(clean,restored,perp2,charge):
    cos = restored/np.sqrt((restored**2+perp2).clip(min=1e-20))
    return (np.abs(clean)<=3)&(restored>=8)&(cos>=.8)&(charge>0)


def extract(info,host):
    file = path(info.kepid,info.quarter)
    assert hashlib.sha256(file.read_bytes()).hexdigest()==info.sha256
    row = dict(kepid=info.kepid,quarter=info.quarter,channel=int(info.channel))
    with fits.open(file) as h:
        mask = (h[2].data&2)!=0
        if mask.sum()<4 or not h[1].header.get('CROWDSAP',np.nan)>=.8:
            return dict(row,status='aperture'),None,None
        a = h[1].data
        t,c,q = (a[k].astype(dt) for k,dt in [('TIME',float),('CADENCENO',int),('QUALITY',int)])
        f,e,r = (a[k][:,mask].astype(float) for k in ('FLUX','FLUX_ERR','COSMIC_RAYS'))
    valid = np.isfinite(t)&((q & ~(16|128|2048))==0)&np.all(np.isfinite(f)&np.isfinite(e)&(e>0),axis=1)
    period = host.koi_period
    dist = np.abs((t-host.koi_time0bk+period/2)%period-period/2)
    idx,baseline = outside(c,f,valid,dist,host.koi_duration/24)
    if len(idx)<500:
        return dict(row,status='sampling'),None,None
    diff = f[idx]-baseline
    noise = np.maximum(1.4826*np.median(abs(diff-np.median(diff,axis=0)),axis=0),
                       np.median(e[idx],axis=0))
    source = np.median(f[idx],axis=0).clip(min=0)
    if not source.sum()>0:
        return dict(row,status='source'),None,None
    image = unit(source/noise)
    scaled = np.linalg.norm(source/noise)
    removed = np.nan_to_num(r[idx])
    charge = removed.clip(min=0).sum(axis=1)
    correction = (q[idx]&128)!=0
    clean = (diff/noise)@image
    full = (diff+removed)/noise
    restored = full@image
    perp2 = np.sum((full-restored[:,None]*image)**2,axis=1)
    ok = flags(clean,restored,perp2,charge)&correction
    row.update(status='ok',n=len(idx),flagged=int(correction.sum()),quiet=int((correction&(abs(clean)<=3)).sum()),
               scale=scaled,hits=int(ok.sum()))
    frames = np.column_stack((t[idx],np.full(len(idx),info.quarter),np.full(len(idx),info.channel),
                              clean,restored,perp2,np.full(len(idx),scaled),ok))
    events = pd.DataFrame(dict(kepid=info.kepid,quarter=info.quarter,channel=int(info.channel),
                          cadence=c[idx][ok],time=t[idx][ok],clean=clean[ok],restored=restored[ok],
                          cosine=restored[ok]/np.linalg.norm(full[ok],axis=1),removed=charge[ok]))
    return row,frames,events


def main(late,restore):
    SCRATCH.mkdir(exist_ok=True)
    records = pd.read_csv(HERE.parent/'offaxis/fields.csv')
    records = records[(records.status=='ok')&((records.quarter>=6)==late)]
    hosts = pd.read_csv(DROPPED/'hosts.csv').set_index('kepid')
    rows,events = [],[]
    label = 'late' if late else 'early'
    for k,g in records.groupby('kepid'):
        data = []
        for r in g.itertuples():
            if restore:
                assert fetch(k,r.quarter)['sha256']==r.sha256
            row,f,e = extract(r,hosts.loc[k])
            rows.append(row)
            if f is not None:
                events.append(e)
                data.append(f)
        if data:
            np.save(SCRATCH/f'{k}_{label}.npy',np.vstack(data),allow_pickle=False)
    coverage = pd.DataFrame(rows)
    hits = pd.concat(events,ignore_index=True)[FIELDS]
    coverage.to_csv(HERE/f'{label}_coverage.csv',index=False,float_format='%.13g')
    hits.to_csv(HERE/f'{label}_events.csv',index=False,float_format='%.16g')
    print(coverage.status.value_counts(),coverage[['n','flagged','quiet','hits']].sum())
    print(coverage.groupby('kepid').hits.sum().describe())


if __name__ == '__main__':
    main('--late' in sys.argv,'--restore' in sys.argv)
