"""Download ESO Phase 3 spectra. Keep only the optical interval on disk."""
from catalogue import ROOT,SCR,np,pd
import sys,requests,re,io,json,time,hashlib
from datetime import datetime,timezone
from astropy.io import fits
sys.path.insert(0,str(ROOT.parent/'teeth'))
from spectrum import air
URL='https://dataportal.eso.org/dataPortal/file/'

def local(r):
    assert re.fullmatch(r'ADP\.[\dT:.-]+',r.dp_id)
    return SCR/(r.dp_id.replace(':','_')+'.npz')

def get(s,r):
    path=local(r)
    if path.exists():return
    u=URL+r.dp_id
    backup=path.with_suffix('.fits')
    if backup.exists():raw=backup.read_bytes()
    else:
        response=s.get(u,timeout=(30,180))
        response.raise_for_status()
        raw=response.content
    assert raw.startswith(b'SIMPLE') and len(raw)<80000000
    with fits.open(io.BytesIO(raw)) as hd:
        h=hd[0].header
        ext=hd[1]
        assert h['SPECSYS']=='BARYCENT' and abs(h['MJD-OBS']-r.t_min)<1.e-4
        assert ext.header['TUNIT1'].lower()=='angstrom'
        assert ext.header['TUCD1']=='em.wl;meta.main'
        assert h['NCOMBINE']==1
        vac=ext.data['WAVE'][0]
        wave=air(2997924580./vac)
        flux=ext.data['FLUX'][0]
        assert np.all(np.diff(wave)>0.)
        use=(wave>4850)&(wave<6900)
        ref=ext.data['WAVE_AIR'][0]
        error=(ref[use]-wave[use])/wave[use]*299792458.
        assert use.sum()>120000 and np.max(np.abs(error))<100
        assert abs(h['ESO QC BJD']-2400000.5-r.t_min)<.04 and abs(h['ESO QC BERV'])<40
        assert h['EXPTIME']>0 and h['SPEC_RES']>=100000
        meta=dict(dp_id=r.dp_id,host=r.hostname,object_name=h.get('OBJECT'),proposal=h.get('PROG_ID'),url=u,
            sha256=hashlib.sha256(raw).hexdigest(),bytes=len(raw),mjd=h['MJD-OBS'],bjd=h['ESO QC BJD'],
            berv=h['ESO QC BERV'],exptime=h['EXPTIME'],snr=h['SNR'],resolution=h['SPEC_RES'],
            specsys=h['SPECSYS'],pipeline=h['PROCSOFT'],ucd=ext.header.get('TUCD1'),
            n=int(use.sum()),median=float(np.nanmedian(flux[use])),dl=float(np.median(np.diff(wave[use]))),
            air_difference_m_s=float(np.median(error)),max_abs_difference_m_s=float(np.max(abs(error))))
        with path.with_suffix('.tmp').open('wb') as f:
            np.savez_compressed(f,wave=wave[use].astype('f8'),flux=flux[use].astype('f4'))
        path.with_suffix('.json').write_text(json.dumps(meta,indent=2))
        path.with_suffix('.tmp').replace(path)

def run():
    rows=list(pd.read_csv(ROOT/'selection.csv').itertuples())
    s=requests.Session()
    s.headers['User-Agent']='SETI-on-a-Shoestring/1.0 (public ESPRESSO analysis, github.com/Griboedow/seti-on-a-shoestring)'
    for rep in range(3):
        for i,r in enumerate(rows):
            if local(r).exists():continue
            t=time.monotonic()
            try:get(s,r)
            except (requests.RequestException,AssertionError,KeyError,OSError) as exc:
                print(datetime.now(timezone.utc),i,r.dp_id,'failure',type(exc).__name__,str(exc)[:65],flush=True)
                if isinstance(exc,requests.HTTPError) and exc.response.status_code in (403,429,503):time.sleep(150)
                time.sleep(20)
                continue
            print(datetime.now(timezone.utc),i+1,len(rows),r.hostname,r.dp_id,flush=True)
            if '--first' in sys.argv:return
            time.sleep(max(5.,25.-(time.monotonic()-t)))
        if all(local(r).exists() for r in rows):break
    meta=pd.DataFrame([json.loads(local(r).with_suffix('.json').read_text()) for r in rows if local(r).exists()])
    meta.to_csv(ROOT/'manifest.csv',index=False)
    print('Finished',len(meta),'of',len(rows),flush=True)

if __name__=='__main__':run()
