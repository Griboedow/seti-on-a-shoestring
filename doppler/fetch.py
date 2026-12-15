"""Cache public calibrated HARPS spectra and their time/velocity metadata."""
from catalog import ROOT,SCR
from astropy.io import fits
import numpy as np,pandas as pd,requests,hashlib,time,sys,io,json,re
from datetime import datetime,timezone
URL='https://dataportal.eso.org/dataPortal/file/'
DATA=SCR/'spectra'
DATA.mkdir(exist_ok=True)
def stamp():return datetime.now(timezone.utc).isoformat(timespec='seconds')
def path(r):
    assert re.fullmatch(r'ADP\.[\dT:.-]+',r.dp_id)
    return DATA/(r.dp_id.replace(':','_')+'.npz')
def get(session,r):
    p=path(r)
    if p.exists():return
    u=URL+r.dp_id
    resp=session.get(u,timeout=(20,140))
    resp.raise_for_status()
    raw=resp.content
    assert raw.startswith(b'SIMPLE') and len(raw)<30_000_000
    with fits.open(io.BytesIO(raw)) as hd:
        h=hd[0].header
        s=hd[1]
        assert h['SPECSYS']=='BARYCENT' and abs(h['MJD-OBS']-r.t_min)<1.e-4
        assert s.header['TUNIT1'].lower()=='angstrom'
        wave=s.data['WAVE'][0]
        flux=s.data['FLUX'][0]
        assert np.all(np.diff(wave)>0)
        use=(wave>4850)&(wave<6900)
        assert use.sum()>120000
        def num(key):
            v=h.get(key)
            return float(v) if v is not None and np.isfinite(float(v)) else None
        meta=dict(dp_id=r.dp_id,host=r.hostname,object_name=h.get('OBJECT'),proposal=h.get('PROG_ID'),url=u,
            sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw),mjd=float(h['MJD-OBS']),bjd=num('ESO DRS BJD'),berv=num('ESO DRS BERV'),
            exptime=num('EXPTIME'),snr=num('SNR'),resolution=num('SPEC_RES'),specsys=h.get('SPECSYS'),ucd=s.header.get('TUCD1'),
            n=int(use.sum()),median=float(np.nanmedian(flux[use])),dl=float(np.median(np.diff(wave[use]))))
        with p.with_suffix('.tmp').open('wb') as f:
            np.savez_compressed(f,wave=wave[use].astype('f8'),flux=flux[use].astype('f4'))
        p.with_suffix('.json').write_text(json.dumps(meta,indent=2))
        p.with_suffix('.tmp').replace(p)
        print(stamp(),r.hostname,r.dp_id,len(raw),meta['bjd'],meta['berv'],flush=True)
def main():
    q=pd.read_csv(ROOT/'selection.csv')
    s=requests.Session()
    s.headers['User-Agent']='SETI-on-a-Shoestring/1.0 (public HARPS analysis, github.com/Griboedow/seti-on-a-shoestring)'
    if '--first' in sys.argv:q=q.head(1)
    for rep in range(3):
        for r in q.itertuples():
            if path(r).exists():continue
            if datetime.now(timezone.utc)>datetime(2026,12,16,0,10,tzinfo=timezone.utc) and '--campaign' in sys.argv:return
            start=time.monotonic()
            try:get(s,r)
            except Exception as e:
                print(stamp(),'ERROR',r.dp_id,type(e).__name__,str(e)[:110],flush=True)
                if '--first' in sys.argv:raise
                if isinstance(e,requests.HTTPError) and e.response.status_code in (403,429,503):
                    time.sleep(120)
                time.sleep(12)
            if '--first' not in sys.argv:time.sleep(max(3,14-(time.monotonic()-start)))
    rows=[json.loads(path(r).with_suffix('.json').read_text()) for r in q.itertuples() if path(r).exists()]
    if '--first' not in sys.argv:pd.DataFrame(rows).to_csv(ROOT/'manifest.csv',index=False)
    print('Finished',len(rows),'of',len(q),flush=True)
if __name__=='__main__':main()
