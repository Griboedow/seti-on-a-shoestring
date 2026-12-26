"""Public Kepler channel-specific pixel response grids."""
from pathlib import Path
import hashlib

from astropy.io import fits
import requests
import pandas as pd

ROOT = Path(__file__).resolve().parent
CACHE = ROOT/'scratch'
BASE = 'https://archive.stsci.edu/missions/kepler/fpc/prf/'
PAIRS = [(7,1),(17,1),(19,1),(9,1),(12,3),(18,3),(14,3),(8,3)]


def name(m,o):
    return f'kplr{m:02d}.{o}_2011265_prf.fits'


def retrieve():
    CACHE.mkdir(exist_ok=True)
    records = []
    for m,o in PAIRS:
        key = name(m,o)
        file = CACHE/key
        if not file.exists():
            r = requests.get(BASE+key, timeout=90)
            r.raise_for_status()
            file.write_bytes(r.content)
        with fits.open(file) as h:
            assert len(h)==6
            assert all(i.verify_checksum()==1 for i in h[1:])
        sha = hashlib.sha256(file.read_bytes()).hexdigest()
        records.append(dict(module=m,output=o,url=BASE+key,size=file.stat().st_size,sha256=sha))
        print(key,flush=True)
    df = pd.DataFrame(records)
    file = ROOT/'calibration.csv'
    if file.exists():
        pd.testing.assert_frame_equal(df,pd.read_csv(file))
    else:
        df.to_csv(file,index=False)


if __name__=='__main__':
    retrieve()
