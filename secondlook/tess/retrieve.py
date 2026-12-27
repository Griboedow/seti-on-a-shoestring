"""Public ExoFOP list, Gaia astrometric cones and eclipse-model query."""
from pathlib import Path
import hashlib
import io
import time

from astropy.coordinates import SkyCoord
from astropy.time import Time
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL = 'https://exofop.ipac.caltech.edu/tess/download_toi.php?sort=toi&output=csv'
TAP = 'https://gea.esac.esa.int/tap-server/tap/async'


def targets():
    path = SCR/'toi.csv'
    if not path.exists():
        r = requests.get(URL, timeout=180)
        r.raise_for_status()
        path.write_bytes(r.content)
    names = {'TIC ID':'tic', 'TOI':'toi', 'TESS Disposition':'label',
             'TFOPWG Disposition':'group', 'RA':'hms', 'Dec':'dms',
             'PM RA (mas/yr)':'pmra', 'PM Dec (mas/yr)':'pmdec',
             'Epoch (BJD)':'epoch', 'Epoch (BJD) err':'epoch_err',
             'Period (days)':'period', 'Period (days) err':'period_err',
             'Duration (hours)':'hours', 'Depth (ppm)':'ppm', 'TESS Mag':'tmag'}
    d = pd.read_csv(path, usecols=names,low_memory=False).rename(columns=names)
    d = d[d.group.isin(['FA','FP'])].copy()
    coord = SkyCoord(d.hms.to_numpy(),d.dms.to_numpy(),unit=['hourangle','deg'])
    d['ra'],d['dec'] = coord.ra.deg,coord.dec.deg
    d['key_id'] = (d.toi*100).round().astype(int)
    assert d.key_id.is_unique
    return d.sort_values('key_id').reset_index(drop=True)


def receive(url,name):
    for _ in range(90):
        time.sleep(6)
        phase = requests.get(url+'/phase',timeout=50)
        phase.raise_for_status()
        if phase.text.strip()=='COMPLETED':
            r = requests.get(url+'/results/result',timeout=150)
            r.raise_for_status()
            assert 0 < len(r.content.splitlines())-1 < 500000
            (SCR/(name+'.csv')).write_bytes(r.content)
            return pd.read_csv(io.BytesIO(r.content))
        if phase.text.strip() in ('ERROR','ABORTED'):
            raise RuntimeError(requests.get(url+'/error',timeout=60).text[:1000])
    raise TimeoutError(url)


if __name__ == '__main__':
    a=targets()
    print('Snapshot SHA-256',hashlib.sha256((SCR/'toi.csv').read_bytes()).hexdigest())
    # Compare, never overwrite the signed-off cohort when ExoFOP changes.
    pd.testing.assert_frame_equal(a,pd.read_csv(ROOT/'targets.csv'),check_dtype=False,
                                  rtol=2e-13,atol=1.e-13)
