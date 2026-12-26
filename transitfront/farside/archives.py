"""Retrieve the historical catalog and photometry without examining the fluxes."""
import hashlib
from pathlib import Path
import time
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
OLD = ROOT.parent/'scratch/older'
URL = 'https://www.astrouw.edu.pl/ogle/ogle3/OIII-CVS/smc/ecl/'


def fetch():
    OLD.mkdir(exist_ok=True, parents=True)
    records = []
    dest = ROOT/'archive.csv'
    fixed = pd.read_csv(dest).set_index('local') if dest.exists() else None
    with requests.Session() as session:
        for name in ['README', 'ident.dat', 'ecl.dat', 'remarks.txt', 'phot.tar.gz']:
            path = OLD/name
            url = URL+name
            if not path.exists():
                time.sleep(1.5)
                r = session.get(url, timeout=(15, 150))
                r.raise_for_status()
                if name.endswith('.gz') and r.content[:2] != b'\x1f\x8b':
                    raise ValueError(url)
                path.write_bytes(r.content)
            sha = hashlib.sha256(path.read_bytes()).hexdigest()
            if fixed is not None and sha != fixed.at[name, 'sha256']:
                raise ValueError(f'Archive changed at {url}')
            records.append(dict(local=name, url=url, size=path.stat().st_size, sha256=sha))
    pd.DataFrame(records).to_csv(dest, index=False)


if __name__ == '__main__':
    fetch()
