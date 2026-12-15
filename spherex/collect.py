"""Follow-up of 21 unresolved moving infrared objects with public SPHEREx DR1 cubes.
Select the 12 brightest J-detected objects by W2 as a positive comparison group.
"""
from pathlib import Path
import numpy as np,pandas as pd,io,requests,hashlib,time,json,sys,csv
from astropy.io import fits
from astropy.wcs import WCS
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://irsa.ipac.caltech.edu/SIA'
def targets():
    path=ROOT/'targets.csv'
    if path.exists():return pd.read_csv(path)
    sys.path.insert(0,str(ROOT.parent/'infrared'))
    from fetch import new_list
    d=pd.read_csv(ROOT.parent/'infrared'/'forced_w3.csv')
    x=new_list()[['CWISE','RA_ICRS','DE_ICRS','pmRA','pmDE','J2MASS','JUHS','JVHS','JDENIS','SpType']]
    d=d.merge(x.dropna(subset=['CWISE']),on='CWISE',validate='one_to_one')
    d=pd.concat([d[~d.J_available].sort_values('W2'),d[d.J_available].nsmallest(12,'W2')]).reset_index(drop=True)
    assert len(d)==33
    d['ra25']=(d.RA_ICRS+9.75*d.pmRA/3600/np.cos(np.deg2rad(d.DE_ICRS)))%360
    d['dec25']=d.DE_ICRS+9.75*d.pmDE/3600
    d.to_csv(path,index=False)
    return d
def getrange(s,u,b,e):
    r=s.get(u,headers={'Range':f'bytes={b}-{e}'},timeout=(12,120))
    r.raise_for_status()
    assert r.status_code==206 and len(r.content)==e-b+1
    assert r.headers.get('Content-Range','').startswith(f'bytes {b}-{e}/')
    return r.content
def one(s,row):
    name=row.CWISE
    dest=SCR/(name+'.npz')
    if dest.exists():return
    q=dict(COLLECTION='spherex_dr1_cube',POS=f'CIRCLE {row.ra25:.10f} {row.dec25:.10f} 0.00001',RESPONSEFORMAT='CSV')
    r=s.get(URL,params=q,timeout=(12,60));r.raise_for_status()
    # IRSA emits commas inside a later JSON field. Read the URL by column
    # name without allowing inference of an index column.
    for rec in csv.DictReader(io.StringIO(r.text)):
        url=rec['access_url']
        assert url.startswith('https://irsa.ipac.caltech.edu/ibe/data/spherex/dr1/hips5_cube/')
        header=getrange(s,url,0,8639)
        h=fits.Header.fromstring(header[2880:].decode('ascii'),sep='')
        assert h['EXTNAME']=='IMAGE' and h['NAXIS1']==512 and h['NAXIS2']==512 and h['NAXIS3']==102
        assert h['BITPIX']==-32 and h['ORDER']==5
        h0=fits.Header.fromstring(header[:2880].decode('ascii'),sep='')
        for key in list(h.keys()):
            if key.startswith(('PS3_','CTYPE3','CNAME3','CUNIT3','CRPIX3','CRVAL3','CDELT3','PV3_','NAXIS3')): del h[key]
        h['WCSAXES']=2;h['NAXIS']=2
        w=WCS(h,naxis=2).celestial
        ra,dec=row.ra25,row.dec25
        x,y=[float(k) for k in w.world_to_pixel_values(ra,dec)]
        if not (0<=x<512 and 0<=y<512):continue
        pos=np.array([[x,y],[x+1,y],[x,y+1]])
        jac=(w.all_pix2world(pos,0)-[ra,dec])[1:]*np.array([np.cos(np.deg2rad(dec)),1])*3600
        jac[:,0]=(jac[:,0]+180*3600)%(360*3600)-180*3600
        print(name,'XY',round(x,3),round(y,3),'area',round(abs(np.linalg.det(jac)),3),flush=True)
        end=getrange(s,url,320898240,320909759)
        extra=fits.PrimaryHDU()
        f=io.BytesIO()
        extra.writeto(f)
        with fits.open(io.BytesIO(f.getvalue()+end)) as hd:
            assert hd[1].name=='SPECTRAL_CHANNELS'
            wave=np.array(hd[1].data['WAVELENGTH']).astype(float)
        # Read the IMAGE extension only. Invalid detector pixels have already
        # been excluded in the DR1 mosaic. Store just the local pixel array.
        b=getrange(s,url,8640,8640+102*512*512*4-1)
        full=np.frombuffer(b,dtype='>f4').reshape(102,512,512)
        x0=max(0,round(x)-28);x1=min(512,round(x)+29)
        y0=max(0,round(y)-28);y1=min(512,round(y)+29)
        cube=full[:,y0:y1,x0:x1].astype(np.float32)
        with dest.with_suffix('.tmp').open('wb') as f:
            np.savez_compressed(f,cube=cube,wave=wave,x=x-x0,y=y-y0,jac=jac)
        meta=dict(name=name,sia=r.url,url=url,sha256_image=hashlib.sha256(b).hexdigest(),
                  start=h0['DATE-BEG'],end=h0['DATE-END'],x=x,y=y,tile=h['NPIX'],nx=x1-x0,ny=y1-y0)
        dest.with_suffix('.json').write_text(json.dumps(meta,indent=2))
        dest.with_suffix('.tmp').replace(dest)
        print(name,'stored',dest.stat().st_size,flush=True)
        return
    raise ValueError(f'No valid tile for {name}')
def main():
    s=requests.Session()
    d=targets()
    if '--first' in sys.argv:d=d.iloc[:1]
    for attempt in range(3):
        for row in d.itertuples():
            if (SCR/(row.CWISE+'.npz')).exists():continue
            try:one(s,row)
            except Exception as err:
                print(row.CWISE,type(err).__name__,str(err)[:160],flush=True)
                if '--first' in sys.argv:raise
                time.sleep(20)
            time.sleep(2)
    print('Saved',len(list(SCR.glob('*.npz'))),flush=True)
if __name__=='__main__':main()

