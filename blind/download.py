"""Small public ZTF cones, bounded in time. Keep a checksum per response."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import time
import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
API = 'https://irsa.ipac.caltech.edu/cgi-bin/ZTF/nph_light_curves'


def download(folder, table, start, end):
    store = ROOT / folder / 'scratch'
    store.mkdir(exist_ok=True)

    def retrieve(r):
        loc = store / f'{r.field}.csv'
        params = dict(CIRCLE=f'{r.ra:.8f} {r.dec:.8f} {2/3600:.9f}',
                      TIME=f'{start} {end}', FORMAT='csv')
        url = requests.Request('GET', API, params=params).prepare().url
        if not loc.exists():
            for n in range(4):
                time.sleep(2**n)
                try:
                    rep = requests.get(url, timeout=(15, 75))
                    rep.raise_for_status()
                    if b'mjd' not in rep.content[:1000].lower():
                        raise ValueError(rep.content[:140])
                    loc.write_bytes(rep.content)
                    break
                except (requests.RequestException, ValueError) as e:
                    print(r.field, str(e)[:185], flush=True)
                    if n == 3:
                        raise
        data = loc.read_bytes()
        print(r.field, len(data), flush=True)
        return dict(field=r.field, url=url, bytes=len(data), sha256=sha256(data).hexdigest())

    with ThreadPoolExecutor(3) as pool:
        out = list(pool.map(retrieve, table.itertuples()))
    pd.DataFrame(out).to_csv(ROOT / folder / 'ztf.csv', index=False)


def optical():
    a = pd.read_csv(ROOT.parent / 'switching/cohort.csv')
    a = a[(a['sample'] == 'candidate') & (a.dec > -28)].copy()
    a.ra += a.pmra * 5 / (3.6e6 * np.cos(np.deg2rad(a.dec)))
    a.dec += a.pmdec * 5 / 3.6e6
    return a


if __name__ == '__main__':
    download('balance', optical(), 58484, 60530)
