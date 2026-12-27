"""Rebuild STIS inputs from the public 50CORON associations."""
from pathlib import Path
import hashlib
import io
import concurrent.futures as cf
import tarfile
import time
import requests
import pandas as pd
from astropy.io import fits

HERE = Path(__file__).resolve().parent
SCR = HERE / 'scratch'
SCR.mkdir(exist_ok=True)
MAST = 'https://mast.stsci.edu/api/v0.1/Download/file?uri=mast:HST/product/'
ESA = ('https://hst.esac.esa.int/tap-server/data?RETRIEVAL_TYPE=OBSERVATION'
       '&OBSERVATIONID={}&CALIBRATIONLEVEL=CALIBRATED&TAPCLIENT=ObsCore')
PROGRAMS = ('14714','15221','15501')


def download(task):
    name, expected = task
    p = SCR / name
    urls = [MAST+name, ESA.format(name[:9])]
    if not p.exists():
        for n in range(4):
            try:
                url = urls[n%2]
                r = requests.get(url,timeout=(12,85))
                r.raise_for_status()
                if n%2 == 0:
                    content = r.content
                else:
                    with tarfile.open(fileobj=io.BytesIO(r.content)) as archive:
                        member, = [f for f in archive if f.name.endswith(name)]
                        content = archive.extractfile(member).read()
                assert content.startswith(b'SIMPLE') and len(content)<10000000
                p.write_bytes(content)
                print(name,len(content),'from',url.split('/')[2],flush=True)
                break
            except Exception as e:
                print(name,str(e)[:95],flush=True)
                time.sleep(2*n+1)
    raw = p.read_bytes()
    sig = hashlib.sha256(raw).hexdigest()
    if expected:
        assert sig == expected, f'{name} changed. Check STIS release.'
    with fits.open(p) as f:
        h = f[0].header
        assert h['ROOTNAME'].lower()==name[:9]
        assert str(h['PROPOSID']) in PROGRAMS and h['TARGNAME'] in ('HD-107146','HD-120066')
        assert h['INSTRUME']=='STIS' and f['SCI'].data.shape==(427,1024)
        assert h['APERTURE']=='50CORON' and h['PROPAPER']=='WEDGEA1.0'
        assert h['OPT_ELEM']=='MIRVIS' and h['DETECTOR']=='CCD'
        return dict(name=name,program=h['PROPOSID'],target=h['TARGNAME'],
                    mjd=h['TEXPSTRT'],exptime=h['TEXPTIME'],pa=h['PA_V3'],sha256=sig)


def files():
    for root in ['od54','odh4','odte']:
        for block in ['0','1']:
            for roll in '12345':
                yield f'{root}{block}{roll}010_crj.fits'


if __name__ == '__main__':
    dest = HERE/'images.csv'
    existing = pd.read_csv(dest).set_index('name').sha256.to_dict() if dest.exists() else {}
    names = list(files())
    if existing:
        assert set(existing)==set(names)
    with cf.ThreadPoolExecutor(4) as pool:
        out = list(pool.map(download,[(name,existing.get(name)) for name in names]))
    if len(out)==30:
        pd.DataFrame(out).to_csv(dest,index=False,float_format='%.13g')
