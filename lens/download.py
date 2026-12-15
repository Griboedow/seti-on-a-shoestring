"""Read the public epoch tables sequentially. Save a small local cutout and hash."""
from index import ROOT,SCR,BASE
import time,requests,hashlib,gzip,io,sys,json
import numpy as np,pandas as pd
from astropy.io import fits
from datetime import datetime,timezone
def file_for(r):
    return SCR/f'f{r.field:02d}_e{r.epoch:03d}.npz'
def one(session,r,field):
    p=file_for(r)
    if p.exists():return
    u=BASE+r.path
    raw=session.get(u,timeout=(20,180))
    raw.raise_for_status()
    with fits.open(io.BytesIO(gzip.decompress(raw.content))) as fitsfile:
        d=fitsfile[1].data
        assert len(d)==r.n and d['coadd_id'][0]==r.tile and d['EPOCH'][0]==r.epoch
        assert abs(float(d['MJDMEAN'][0])-r.mjd)<1e-4
        ra=np.deg2rad((d['ra']-field.center_ra+180)%360-180)
        dec=np.deg2rad(d['dec'])
        d0=np.deg2rad(field.center_dec)
        z=np.sin(d0)*np.sin(dec)+np.cos(d0)*np.cos(dec)*np.cos(ra)
        x=np.cos(dec)*np.sin(ra)/z*206264.80625
        y=(np.cos(d0)*np.sin(dec)-np.sin(d0)*np.cos(dec)*np.cos(ra))/z*206264.80625
        take=np.hypot(x,y)<field.radius
        keys='ra dec flux dflux qf rchi2 fracflux fwhm dx dy nm flags_unwise flags_info primary'.split()
        a={k:d[k][take].astype(d[k].dtype.newbyteorder('=')) for k in keys}
        a.update(x=x[take],y=y[take],row=np.flatnonzero(take))
        with p.with_suffix('.tmp').open('wb') as f:np.savez_compressed(f,**a)
    m=dict(field=r.field,epoch=r.epoch,url=u,sha256=hashlib.sha256(raw.content).hexdigest(),
           size=len(raw.content),n=len(d),kept=int(take.sum()))
    p.with_suffix('.json').write_text(json.dumps(m,indent=2))
    p.with_suffix('.tmp').replace(p)
    print(datetime.now(timezone.utc).isoformat(timespec='seconds'),r.field,r.epoch,m['n'],m['kept'],flush=True)
def main():
    s=requests.Session()
    targets=pd.read_csv(ROOT/'targets.csv',index_col='field')
    q=pd.read_csv(ROOT/'epochs.csv')
    if '--first' in sys.argv:q=q.head(1)
    for k in range(3):
        for r in q.itertuples():
            if file_for(r).exists():continue
            try:one(s,r,targets.loc[r.field])
            except Exception as e:
                print(r.field,r.epoch,type(e).__name__,str(e)[:160],flush=True)
                if '--first' in sys.argv:raise
                time.sleep(20)
            time.sleep(4)
    manifest=[json.loads(file_for(r).with_suffix('.json').read_text()) for r in q.itertuples() if file_for(r).exists()]
    if '--first' not in sys.argv:pd.DataFrame(manifest).to_csv(ROOT/'manifest.csv',index=False)
    print('Saved',len(manifest),'of',len(q),flush=True)
if __name__=='__main__':main()
