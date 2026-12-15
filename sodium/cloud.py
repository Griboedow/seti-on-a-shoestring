"""Read the same Level 2 FITS pixels from NASA's public archive on AWS."""
from pathlib import Path
import io,hashlib,json,time,sys
import requests,numpy as np,pandas as pd
from astropy.io import fits
from astropy.wcs import WCS
from observe_m5 import ROOT,SCR,observe
PREFIX='https://irsa.ipac.caltech.edu/ibe/data/spherex/'
AWS='https://nasa-irsa-spherex.s3.us-east-1.amazonaws.com/'
BLOCK=2880

def padded(n):
    return ((n+BLOCK-1)//BLOCK)*BLOCK

def cutout(session,r,t):
    assert r.url.startswith(PREFIX)
    url=AWS+r.url.removeprefix(PREFIX)
    mem=io.BytesIO()
    ranges=[]
    etag=None
    def read(lo,n):
        nonlocal etag
        lo,n=int(lo),int(n)
        hdr={'Range':f'bytes={lo}-{lo+n-1}'}
        if etag:hdr['If-Match']=etag
        with session.get(url,headers=hdr,timeout=(18,80),stream=True) as resp:
            resp.raise_for_status()
            assert resp.status_code==206
            scope,size=resp.headers['Content-Range'].split('/')
            assert scope==f'bytes {lo}-{lo+n-1}' and int(size)<90_000_000
            if etag:assert etag==resp.headers['ETag']
            etag=resp.headers['ETag']
            raw=resp.content
        assert len(raw)==n
        ranges.append((lo,n,hashlib.sha256(raw).hexdigest()))
        mem.seek(lo)
        mem.write(raw)
        mem.seek(lo)
        return int(size)
    def header(pos):
        mem.seek(pos)
        a=fits.Header.fromfile(mem)
        return a,mem.tell()
    total=read(0,20*BLOCK)
    _,at=header(0)
    h,data=header(at)
    assert h['EXTNAME']=='IMAGE' and h['BITPIX']==-32 and abs(h['MJD-BEG']-r.mjd)<1.e-4
    nx,ny=h['NAXIS1'],h['NAXIS2']
    x,y=WCS(h).celestial.all_world2pix([[t.ra25,t.dec25]],0)[0]
    x0=max(0,int(np.floor(x))-12)
    y0=max(0,int(np.floor(y))-12)
    y1=min(ny,int(np.floor(y))+14)
    x1=min(nx,int(np.floor(x))+14)
    assert x1>x0 and y1>y0
    size=padded(nx*ny*4)
    start=data+size
    read(start,24*BLOCK)
    flags,index=header(start)
    assert flags['EXTNAME']=='FLAGS' and flags['ZTILE1']==nx and flags['ZTILE2']==1
    assert flags['NAXIS1']==8 and flags['NAXIS2']==ny and 'THEAP' not in flags
    mem.seek(index+8*y0)
    pairs=np.frombuffer(mem.read(8*(y1-y0)),dtype='>i4').reshape(-1,2)
    lo=int(pairs[:,1].min())
    hi=int(pairs.sum(axis=1).max())
    assert 0<=lo<hi<=flags['PCOUNT']
    start=index+padded(ny*8+flags['PCOUNT'])
    read(start,14*BLOCK)
    var,variance=header(start)
    assert var['EXTNAME']=='VARIANCE' and var['NAXIS1']==nx and var['NAXIS2']==ny and var['BITPIX']==-32
    # The static EPSF library and wavelength calibration follow the ZODI plane.
    read(variance+size,14*BLOCK)
    tail=variance+size*2
    assert 0<total-tail<6_000_000
    read(tail,total-tail)
    for p in (data,variance):read(p+4*nx*y0,4*nx*(y1-y0))
    read(index+ny*8+lo,hi-lo)
    mem.seek(0)
    product=io.BytesIO()
    region=np.s_[y0:y1,x0:x1]
    with fits.open(mem,memmap=False) as ff:
        assert [x.name for x in ff[1:]]==['IMAGE','FLAGS','VARIANCE','ZODI','EPSF','WCS-WAVE']
        items=[fits.PrimaryHDU()]
        for k in ('IMAGE','FLAGS','VARIANCE'):
            hdr=ff[k].header.copy()
            for axis,v in [(1,x0),(2,y0)]:
                for key in list(hdr):
                    if key.startswith(f'CRPIX{axis}'):hdr[key]-=v
            items.append(fits.ImageHDU(ff[k].section[region],header=hdr,name=k))
        items.extend([ff['EPSF'],ff['WCS-WAVE']])
        fits.HDUList(items).writeto(product)
    raw=product.getvalue()
    meta=dict(key=r.key,url=url,sha256=hashlib.sha256(raw).hexdigest(),size=len(raw),
              etag=etag.strip('"'),transfer=sum(d[1] for d in ranges),start_x=x0,start_y=y0,
              ranges_hash=hashlib.sha256(json.dumps(ranges).encode()).hexdigest())
    return raw,meta

def retrieve(session,r,t):
    p=observe.collect.file_for(r)
    if p.exists():return
    raw,meta=cutout(session,r,t)
    p.with_suffix('.json').write_text(json.dumps(meta))
    p.with_suffix('.tmp').write_bytes(raw)
    p.with_suffix('.tmp').replace(p)
    print(observe.collect.now(),r.key,'S3',meta['transfer'],flush=True)

def check():
    """Compare the smaller native cutout with a saved IRSA product from the same exposure."""
    q=pd.read_csv(ROOT/'selection.csv',dtype={'id':str})
    stars=pd.read_csv(ROOT/'targets.csv',dtype={'id':str}).set_index('id')
    group=q[q.id.isin(stars.index[:2])].groupby(['id','release']).head(2)
    assert len(group)==8
    test=SCR/'compare'
    test.mkdir(exist_ok=True)
    s=observe.collect.session()
    results=[]
    for r in group.itertuples():
        t=stars.loc[r.id]
        observe.collect.SCR=SCR
        ref=observe.photometry.measure(r,t)
        observe.collect.SCR=test
        retrieve(s,r,t)
        new=observe.photometry.measure(r,t)
        p=observe.collect.file_for(r)
        with fits.open(SCR/p.name) as a,fits.open(p) as b:
            x,y=[int(round(a[1].header[key]-b[1].header[key])) for key in ('CRPIX1','CRPIX2')]
            h,w=b[1].data.shape
            for k in ('IMAGE','VARIANCE','FLAGS'):
                np.testing.assert_array_equal(a[k].data[y:y+h,x:x+w],b[k].data)
            for k in ('WCS-WAVE','EPSF'):
                assert a[k].data.tobytes()==b[k].data.tobytes()
        np.testing.assert_allclose(new['wave'],ref['wave'],rtol=0.,atol=1.e-10)
        assert new['accepted']==ref['accepted'] and new['n_good']==ref['n_good']
        diff=np.nan
        if 'mJy' in ref:
            diff=new['mJy']/ref['mJy']-1.
            assert abs(diff)<2.e-6
        results.append(dict(key=r.key,release=r.release,pixels=h*w,identical=True,
                            accepted=ref['accepted'],relative_flux_change=diff))
        time.sleep(2.)
    out=pd.DataFrame(results)
    out.to_csv(ROOT/'cloud_check.csv',index=False,lineterminator='\n')
    print(out.to_string(index=False),flush=True)

if __name__=='__main__':
    if '--check' in sys.argv:check()
    else:
        from observe_m5 import run
        observe.collect.retrieve=retrieve
        run()
