"""Download and verify the WISE time-domain catalog index."""
from pathlib import Path
import requests,hashlib
from astropy.io import fits
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
BASE='https://unwise.me/data/neo7/untimely-catalog/'
INDEX='untimely_index-neo7.fits.gz'
def get_index():
    path=SCR/INDEX
    if not path.exists():
        r=requests.get(BASE+INDEX+'.md5',timeout=40)
        r.raise_for_status()
        checksum=r.text.split()[0].strip()
        print('Published digest',checksum,flush=True)
        r=requests.get(BASE+INDEX,timeout=240)
        r.raise_for_status()
        assert hashlib.md5(r.content).hexdigest()==checksum
        path.write_bytes(r.content)
    return fits.getdata(path,1)
if __name__=='__main__':
    d=get_index()
    print(len(d),d.names,d[0])
