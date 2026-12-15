"""Acquire independent optical observations and check wavelength and timing metadata."""
from geometry import ROOT,SCR,np,pd,exposure
from photometry import hash_inputs
from astropy.io import fits
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
from astropy import units as u
import sys
sys.path.insert(0,str(ROOT.parent/'teeth'))
from spectrum import air
iers.conf.auto_download=False
SITE=EarthLocation.from_geodetic(-70.404*u.deg,-24.627*u.deg,2635*u.m)
TARGET=SkyCoord(ra=84.2992798*u.deg,dec=-80.4646041*u.deg)
import re,requests,hashlib,time,json,io
from pathlib import Path
DATA=SCR/'spectra'
DATA.mkdir(exist_ok=True)
URL='https://dataportal.eso.org/dataPortal/file/'

def local(dp):
    assert re.fullmatch(r'ADP\.[\dT:.-]+',dp)
    return DATA/(dp.replace(':','_')+'.npz')

def fetch(s,r):
    p=local(r.dp_id)
    if p.exists():return json.loads(p.with_suffix('.json').read_text())
    url=URL+r.dp_id
    raw=p.with_suffix('.fits')
    if not raw.exists():
        for i in range(4):
            try:
                reply=s.get(url,timeout=(30,160))
                reply.raise_for_status()
                assert reply.content[:6]==b'SIMPLE'
                raw.write_bytes(reply.content)
                break
            except requests.RequestException:
                if i==3:raise
                time.sleep(8*(i+1))
    with fits.open(raw) as f:
        h=f[0].header
        e=f[1]
        assert h['SPECSYS']=='BARYCENT' and abs(h['MJD-OBS']-r.t_min)<1.e-4
        # Older ESPRESSO products coadd several exposures. Recover their starts
        # from provenance filenames and assume equal times within the sequence.
        n=int(h['NCOMBINE'])
        starts=[h[f'PROV{i+1}'].split('ESPRE.')[-1].removesuffix('.fits') for i in range(n)]
        if n>1:
            sub=Time(starts,format='isot',scale='utc',location=SITE)
            assert abs(sub.mjd.min()-r.t_min)<1.e-4
        else:
            sub=Time([r.t_min],format='mjd',scale='utc',location=SITE)
        sub=sub+float(h['EXPTIME'])/n/2*u.s
        bjds=(sub.tdb+sub.light_travel_time(TARGET)).jd
        bjd=float(h.get('ESO QC BJD',np.mean(bjds)))
        berv=float(h.get('ESO QC BERV',np.mean(TARGET.radial_velocity_correction(obstime=sub).to_value(u.km/u.s))))
        assert abs(bjd-2400000.5-r.t_min)<.04 and abs(berv)<40
        assert h['EXPTIME']>0 and h['SPEC_RES']>=100000
        assert e.header['TUCD1']=='em.wl;meta.main' and e.header['TUNIT1'].lower()=='angstrom'
        sky=air(2997924580./e.data['WAVE'][0])
        flux=e.data['FLUX'][0]
        assert np.all(np.diff(sky)>0.) and np.nanmedian(sky)>4000.
        use=(sky>4850)&(sky<6900)
        assert np.sum(use)>120000
        meta=dict(dp_id=r.dp_id,host=r.hostname,object_name=h.get('OBJECT'),proposal=h.get('PROG_ID'),url=url,
            sha256=hashlib.sha256(raw.read_bytes()).hexdigest(),bytes=raw.stat().st_size,mjd=h['MJD-OBS'],
            bjd=bjd,berv=berv,exptime=h['EXPTIME'],snr=h['SNR'],resolution=h['SPEC_RES'],
            sub_bjd=json.dumps(bjds.tolist()),bjd_source='pipeline' if 'ESO QC BJD' in h else 'provenance',
            specsys=h['SPECSYS'],pipeline=h['PROCSOFT'],n=int(use.sum()),ncombine=h['NCOMBINE'])
        with p.with_suffix('.tmp').open('wb') as out:
            np.savez_compressed(out,wave=sky[use].astype('f8'),flux=flux[use].astype('f4'))
        p.with_suffix('.json').write_text(json.dumps(meta,indent=2))
        p.with_suffix('.tmp').replace(p)
        return meta

def run():
    assert hash_inputs()==json.loads((ROOT/'lock.json').read_text())
    rows=pd.read_csv(ROOT/'selection.csv').query('t_exptime<=1800')
    out=[]
    s=requests.Session()
    s.headers['User-Agent']='SETI-on-a-Shoestring/1.0 (public ESPRESSO analysis, github.com/Griboedow/seti-on-a-shoestring)'
    for r in rows.itertuples():
        m=fetch(s,r)
        out.append(m)
        print(len(out),m['dp_id'],m['ncombine'],m['bjd'],flush=True)
        time.sleep(1.)
    g=pd.DataFrame(out)
    g['weight'],g['velocity_kms']=exposure(pd.read_csv(ROOT/'prediction.csv').phase.iloc[0],g.bjd,g.exptime)
    g.to_csv(ROOT/'espresso.csv',index=False,float_format='%.16g')

if __name__=='__main__':run()
