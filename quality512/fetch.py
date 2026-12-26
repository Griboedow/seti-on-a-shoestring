"""Use the published, pinned TESS pairs without consulting any light curve."""
from pathlib import Path
import hashlib
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / 'scratch'


def targets():
    source = ROOT.parent / 'echoes'
    for name in ('', 'additional_'):
        fast = pd.read_csv(source / ('fast_' + name + 'manifest.csv'))
        slow = pd.read_csv(source / (name + 'manifest.csv'))
        for a in fast.itertuples():
            b = slow[(slow.archive_tic == a.archive_tic) & (slow.sector == a.sector)]
            assert len(b) == 1
            yield 'later' if name else 'first', a, next(b.itertuples())


def local(r):
    return CACHE / r.url.split('/')[-1]


def download():
    CACHE.mkdir(exist_ok=True)
    for phase, a, b in targets():
        for r in (a, b):
            p = local(r)
            if p.exists() and hashlib.sha256(p.read_bytes()).hexdigest() == r.sha256:
                continue
            response = requests.get(r.url, timeout=90)
            response.raise_for_status()
            assert hashlib.sha256(response.content).hexdigest() == r.sha256
            p.write_bytes(response.content)
            print(phase, r.archive_tic, r.sector, r.cadence, flush=True)


if __name__ == '__main__':
    download()
