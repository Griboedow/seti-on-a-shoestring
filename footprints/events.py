"""Download the published TESS flare candidates without later observations."""
from pathlib import Path
import hashlib,requests
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://zenodo.org/records/14179313/files/Table3_flare_catalog.csv'
DIGEST='027115b261503f895f1cee94c0f4246c'
def events():
    dest=SCR/'Table3_flare_catalog.csv'
    if not dest.exists():
        r=requests.get(URL,timeout=(22,100))
        r.raise_for_status()
        assert hashlib.md5(r.content).hexdigest()==DIGEST
        dest.write_bytes(r.content)
    assert hashlib.md5(dest.read_bytes()).hexdigest()==DIGEST
    return dest

if __name__=='__main__':print(events().stat().st_size)
