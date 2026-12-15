"""Retrospective check of pulse shape with the independently sampled 20 s products."""
import hashlib,io,time
import numpy as np
import pandas as pd
from astropy.io import fits
from archive import ROOT,CACHE,products,client,BUCKET,COLS
from detect import valid,floors
from vet import fit_shape


def fast(r):
    path=CACHE/f'fast_{r.TICID}_{r.sector}.npz'
    if not path.exists():
        names=sorted((k,n) for k,n in products(r.TICID,r.sector) if k.endswith('fast-lc.fits'))
        if not names:return None
        name,size=names[-1]
        url=BUCKET+name
        resp=client().get(url,timeout=90)
        resp.raise_for_status()
        assert len(resp.content)==size
        with fits.open(io.BytesIO(resp.content),memmap=False) as ff:
            a,b=ff[0].header,ff[1].header
            assert a['TICID']==r.TICID and a['SECTOR']==r.sector
            assert abs(float(b['TIMEDEL'])*86400.-20.)<.1
            d={k:ff[1].data[name].astype('i8' if k in ('cad','flag') else 'f8') for k,name in COLS.items()}
            np.savez_compressed(path,**d,url=url,size=size,sha256=hashlib.sha256(resp.content).hexdigest())
        time.sleep(.2)
    with np.load(path) as a:
        return {k:a[k] for k in COLS},{k:a[k].item() for k in ('url','size','sha256')}


def main():
    q=pd.read_csv(ROOT/'vetting.csv')
    traces=[];out=[]
    for r in q.itertuples():
        loaded=fast(r)
        if loaded is None:continue
        d,meta=loaded
        ok=valid(d,0.,1e5)
        noise=floors(d,ok)
        ix=ok&(abs(d['time']-r.peak_btjd)<=45/1440.)
        dt=(d['time'][ix]-r.peak_btjd)*1440.
        y=(d['pdc'][ix]-np.median(d['pdc'][ok]))/noise['pdc']
        rec=dict(TICID=r.TICID,sector=r.sector,n=len(dt),**meta)
        curve=dict(TICID=r.TICID,sector=r.sector,minutes=dt,flux_noise_units=y)
        for k in ['box','flare']:
            pars,fitted=fit_shape(dt,y,k,exposure_s=20.)
            rec.update(pars)
            curve[k]=fitted
        rec['box_over_flare_rss']=rec['box_rss']/rec['flare_rss']
        rec['rss_reduction_noise_units']=rec['box_rss']-rec['flare_rss']
        print(r.TICID,r.sector,len(dt),rec['box_over_flare_rss'],rec['flare_scale_min'],flush=True)
        out.append(rec)
        traces.append(pd.DataFrame(curve))
    pd.DataFrame(out).to_csv(ROOT/'fast_fits.csv',index=False,float_format='%.12g')
    pd.concat(traces).to_csv(ROOT/'fast_profiles.csv',index=False,float_format='%.12g')


if __name__=='__main__':main()
