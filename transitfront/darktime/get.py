"""One HEASARC stream. Obtain BAT first. Retrieve ASM after freezing BAT."""
from pathlib import Path
import hashlib
import sys
import time

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent / 'scratch' / 'darktime'
BASE = 'https://heasarc.gsfc.nasa.gov/FTP/'
BAT = BASE + 'swift/data/batsources/monitoring/'
ASM = BASE + 'xte/data/archive/ASMProducts/definitive_1dwell/lightcurves/'


def sources(soft):
    for r in pd.read_csv(ROOT / 'targets.csv').itertuples():
        if soft:
            path = f'xa_{r.asm}_d1.lc'
            url = ASM + path
        else:
            path = r.bat + '_o2609.lc.gz'
            hemi = 'south' if r.dec < 0 else 'north'
            url = BAT + hemi + '/' + path
        yield r.name, path, url


def download(soft):
    if soft and not (ROOT / 'bat.csv').exists():
        raise ValueError('Run the hard-band analysis first')
    SCR.mkdir(parents=True, exist_ok=True)
    records = []
    failed = []
    out = ROOT / ('asm_files.csv' if soft else 'bat_files.csv')
    old = pd.read_csv(out).set_index('local') if out.exists() else None
    with requests.Session() as session:
        for name, path, url in sources(soft):
            target = SCR / path
            if not target.exists():
                try:
                    time.sleep(1)
                    data = session.get(url, timeout=(15, 80))
                    data.raise_for_status()
                    payload = data.content
                    if not payload.startswith((b'SIMPLE', b'\x1f\x8b')):
                        raise ValueError(f'Bad archive file {url}')
                    target.write_bytes(payload)
                except requests.RequestException as e:
                    print(e, flush=True)
                    failed.append(path)
                    time.sleep(4)
                    if len(failed) >= 3:
                        break
                    continue
            sha = hashlib.sha256(target.read_bytes()).hexdigest()
            if old is not None and sha != old.at[path, 'sha256']:
                raise ValueError(f'Archive changed at {url}')
            records.append(dict(name=name, local=path, url=url, sha256=sha))
    if failed:
        raise OSError(f'Archive unavailable for {failed}')
    pd.DataFrame(records).to_csv(out, index=False)


if __name__ == '__main__':
    download('--asm' in sys.argv)
