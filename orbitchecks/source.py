"""Public inputs to the two Kepler checks. Verify the original uncompressed bytes."""
import gzip
import hashlib
import json
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / 'scratch'
BASE = 'https://content.cld.iop.org/journals/0067-0049/225/1/9/revision1/'
SHA = {2: '8cd04f512f91b0ac38159a19b378540ae4cd52edf3ba8ccf5ac1810a200f88ed',
       3: '74c90c022b7e552a6862518d7a7de926981325f1cb07f43278a4a1b43cb593d5'}


def get(name, url, expected):
    path = SCRATCH / name
    compressed = name.endswith('.gz')
    if not path.exists():
        r = requests.get(url, timeout=90)
        r.raise_for_status()
        data = r.content
    else:
        data = path.read_bytes()
        if compressed:
            data = gzip.decompress(data)
    if hashlib.sha256(data).hexdigest() != expected:
        raise ValueError(f'Snapshot changed at {url}')
    if not path.exists():
        path.write_bytes(gzip.compress(data) if compressed else data)
    return path


def tables():
    SCRATCH.mkdir(exist_ok=True)
    t2, t3 = [get(f't{i}', BASE + f'apjsaa25b0t{i}_mrt.txt', SHA[i]) for i in [2, 3]]
    koi = json.loads((ROOT.parent / 'transits/manifest.json').read_text())[2]
    cat = pd.read_csv(get(koi['file'], koi['url'], koi['sha256_uncompressed']))
    cat['koi'] = cat.kepoi_name.str[1:].astype(float)
    names = pd.read_csv(t2, sep=r'\s+', skiprows=25, names=['koi', 'epoch', 'e_epoch',
                        'period', 'e_period', 'duration', 'depth', 'snr', 'ratio'])
    meta = names.merge(cat, on='koi', validate='1:1').query("koi_disposition == 'CONFIRMED'")
    # Pick columns by fixed width. Quality flags can be blank.
    df = pd.read_fwf(t3, skiprows=46,
        colspecs=[(0, 7), (8, 12), (13, 24), (25, 35), (36, 43),
                  (69, 79), (80, 89), (92, 94), (95, 96)],
        names=['koi', 'n', 'day', 'oc', 'e_oc', 'depth', 'e_depth', 'out', 'over'])
    assert len(names) == 2599 and len(df) == 295187
    assert not df.duplicated(['koi', 'n']).any()
    return meta.set_index('koi'), df[df.koi.isin(meta.koi)].sort_values(['koi', 'n'])
