"""Resolve paired integrations in TESS guest programs using MAST's public S3 listing."""
from concurrent.futures import ThreadPoolExecutor
import hashlib
from pathlib import Path
import re
import sys
import time
import xml.etree.ElementTree as ET

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT/'scratch'
GI = 'https://heasarc.gsfc.nasa.gov/docs/tess/data/approved-programs'
BASE = 'https://stpubdata.s3.amazonaws.com/'


def get(url, dest, size=None):
    if not dest.exists():
        for i in range(3):
            try:
                time.sleep(1.)
                response = requests.get(url, timeout=(15, 100))
                response.raise_for_status()
                if size and size != len(response.content):
                    raise OSError('incomplete file')
                dest.write_bytes(response.content)
                break
            except requests.HTTPError as ex:
                if ex.response.status_code == 429:
                    raise RuntimeError('Archive rate limit, stop here') from ex
                if ex.response.status_code in (403,404) or i == 2:
                    raise
                time.sleep(5*(i+1))
            except (OSError, requests.RequestException):
                if i == 2:
                    raise
                time.sleep(5*(i+1))
    data = dest.read_bytes()
    if size and len(data) != size:
        raise ValueError(f'Check incomplete file {dest}')
    return data


def program(name):
    raw = get(f'{GI}/cycle{int(name[1:3])}/{name}.txt', SCRATCH/(name+'.txt'))
    sector, rows = None, []
    for line in raw.decode('utf-8', errors='replace').splitlines():
        if line.startswith('# Sector'):
            sector = int(line.split()[2])
        if line[:1].isdigit() and '20SECONDTARGET' in line:
            tic, ra, dec, mag, *_ = line.split(',')
            assert sector is not None
            rows.append((int(tic),sector,float(mag)))
    return pd.DataFrame(rows,columns=['tic','sector','mag']).sort_values('sector')


def sample():
    parts = []
    for name, a, b, low, high in [('compact','G04137','G06161',0,16),
                                   ('bright','G05144','G06200',8,11.5)]:
        x = program(a).drop_duplicates('tic')
        y = program(b).drop_duplicates('tic', keep='last')
        z = x.merge(y, on='tic', suffixes=('_early','_late'))
        parts.append(z[z.mag_early.between(low,high) & z.mag_late.between(low,high)].assign(group=name))
    result = pd.concat(parts).sort_values('tic')
    assert result.tic.is_unique and len(result) == 240
    return result


def files(pair):
    tic, sector = pair
    identity = f'{tic:016d}'
    prefix = f'tess/public/tid/s{sector:04d}/'+'/'.join(re.findall('....',identity))+'/'
    row = dict(tic=tic,sector=sector)
    try:
        data = get(BASE+'?list-type=2&prefix='+requests.utils.quote(prefix, safe=''),
                   SCRATCH/f'{tic}_{sector}.xml')
        keys = {c.find('{*}Key').text:int(c.find('{*}Size').text)
                for c in ET.fromstring(data).findall('{*}Contents')}
        for mode, suffix in [('slow','-s_lc.fits'),('fast','-a_fast-lc.fits')]:
            choices = sorted(k for k in keys if k.endswith(suffix))
            if not choices:
                return dict(row,status='missing_'+mode)
            key = choices[-1]
            raw = get(BASE+key, SCRATCH/Path(key).name, keys[key])
            row[mode] = key
            row[mode+'_hash'] = hashlib.sha256(raw).hexdigest()
    except (requests.RequestException, OSError, ET.ParseError) as err:
        return dict(row,status=type(err).__name__)
    return dict(row,status='ok')


def run(stage):
    SCRATCH.mkdir(exist_ok=True)
    file = ROOT/'targets.csv'
    if not file.exists():
        sample().to_csv(file,index=False)
    targets = pd.read_csv(file)
    keys = list(zip(targets.tic,targets['sector_'+stage]))
    manifest = ROOT/(stage+'_files.csv')
    if manifest.exists():
        old = pd.read_csv(manifest)
        keys = list(zip(old[old.status == 'ok'].tic,old[old.status == 'ok'].sector))
    rows = []
    with ThreadPoolExecutor(2) as pool:
        for i, batch in enumerate(pool.map(files, keys)):
            rows.append(batch)
            if i % 10 == 0:
                print(stage,i+1,pd.Series([r['status'] for r in rows]).value_counts().to_dict(),flush=True)
                pd.DataFrame(rows).to_csv(SCRATCH/(stage+'_progress.csv'),index=False)
    if not manifest.exists():
        pd.DataFrame(rows).to_csv(manifest,index=False)
    else:
        pd.testing.assert_frame_equal(pd.DataFrame(rows),old[old.status == 'ok'].reset_index(drop=True))


if __name__ == '__main__':
    run('late' if '--late' in sys.argv else 'early')
