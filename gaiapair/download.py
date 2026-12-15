"""Fetch processed Gaia DR4 epoch photometry without printing flux values."""
from pathlib import Path
import requests,zipfile,io,hashlib,time,sys
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
IDS={'A':'6254212221163830016','B':'6254212221163829376'}
URL='https://gea.esac.esa.int/data-server/data'
def get(k,product='EPOCH_PHOTOMETRY',fmt='fits'):
    path=SCR/(k+'_'+product+'.'+fmt)
    if path.exists():return path
    q=dict(VALID_DATA='false',ID=IDS[k],RELEASE='Gaia DR4',DATA_STRUCTURE='DATAMODEL_GAIA',FORMAT=fmt,RETRIEVAL_TYPE=product,USE_ZIP_ALWAYS='true')
    for trial in range(4):
        try:
            r=requests.get(URL,params=q,timeout=(20,145))
            if r.ok or trial==3:
                break
        except requests.RequestException:
            if trial==3:
                raise
        time.sleep(20*(1+trial))
    print(r.status_code,r.headers.get('Content-Type'),len(r.content))
    if not r.ok:
        print(r.text[-490:])
        r.raise_for_status()
    buf=r.content
    if buf[:2]==b'PK':
        with zipfile.ZipFile(io.BytesIO(buf)) as z:
            print(z.namelist()[:3])
            names=[n for n in z.namelist() if n.lower().endswith('.'+fmt)]
            assert len(names)==1
            buf=z.read(names[0])
    path.write_bytes(buf)
    return path

if __name__=='__main__':
    for k in IDS:
        product='EPOCH_ASTROMETRY' if '--ast' in sys.argv else 'EPOCH_PHOTOMETRY_CCD' if '--ccd' in sys.argv else 'EPOCH_PHOTOMETRY'
        p=get(k,product)
        print(k,p.stat().st_size,hashlib.sha256(p.read_bytes()).hexdigest())
        from astropy.io import fits
        with fits.open(p) as data:
            print(data[1].columns.names)
