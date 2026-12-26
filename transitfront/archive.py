"""Fetch the three independent samples with one sequential stream per host.

No scientific measurements are scored here. Run from transitfront/.
"""
import argparse
import gzip
import hashlib
import re
import time
from pathlib import Path

import numpy as np
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
KMT = 'https://kmtnet.kasi.re.kr/~ulens/event/'
K2 = 'https://stpubdata.s3.amazonaws.com/k2/public/'
ECL = 'https://www.astrouw.edu.pl/ogle/ogle4/OCVS/smc/ecl/'
TAP = 'https://exoplanetarchive.ipac.caltech.edu/TAP/sync?query=select+'
K2_CATALOG = (TAP + 'epic_hostname%2Cpl_name%2Cpl_orbper%2Cpl_tranmid%2Cpl_trandur'
              '%2Cpl_trandep%2Ck2_campaigns%2Cpl_orbpererr1%2Cpl_tranmiderr1'
              '%2Cdisposition+from+k2pandc+where+default_flag%3D1&format=csv')
PS = (TAP + 'pl_name%2Cpl_orbper%2Cpl_tranmid%2Cpl_trandur%2Cpl_orbpererr1'
      '%2Cpl_tranmiderr1+from+pscomppars+where+tran_flag%3D1&format=csv')
session = requests.Session()


def fetch(test, sources, more=False):
    """Check archived hashes on replay. Refuse silent changes to file contents."""
    folder = SCR / test
    folder.mkdir(exist_ok=True, parents=True)
    records = []
    dest = ROOT / test / ('more/files.csv' if more else 'files.csv')
    archive = pd.read_csv(dest).set_index('local') if dest.exists() else None
    for i, (name, url) in enumerate(sources):
        path = folder / name
        if not path.exists():
            for attempt in range(3):
                time.sleep(1.2 if test == 'gain' else 0.3)
                try:
                    r = session.get(url, timeout=(15, 180))
                    r.raise_for_status()
                    payload = r.content
                    if payload[:32].lower().lstrip().startswith((b'<html', b'<!doctype')):
                        raise ValueError(f'HTML returned for {name}')
                    if name.endswith('.gz') and payload[:2] != b'\x1f\x8b':
                        raise ValueError(f'Expected gzip for {name}')
                    if name.endswith('.fits') and not payload.startswith(b'SIMPLE'):
                        raise ValueError(f'Expected FITS for {name}')
                    path.with_suffix('.part').write_bytes(payload)
                    path.with_suffix('.part').replace(path)
                    break
                except (requests.RequestException, ValueError) as e:
                    print(name, e, flush=True)
                    if attempt < 2:
                        time.sleep(3 * 2**attempt)
        if path.exists():
            sha = hashlib.sha256(path.read_bytes()).hexdigest()
            if archive is not None and name in archive.index:
                if sha != archive.at[name, 'sha256']:
                    raise ValueError(f'Input changed at {url}')
            records.append(dict(local=name, url=url, size=path.stat().st_size, sha256=sha))
        else:
            raise OSError(f'Could not obtain {url}')
        if i % 20 == 0:
            print(test, i+1, name, flush=True)
    return records


def gain():
    folder = SCR / 'gain'
    catalog = fetch('gain', [(f'{y}.dat', f'{KMT}{y}/listpage.dat') for y in (2024, 2025)])
    rows = []
    for y in (2024, 2025):
        d = pd.read_csv(folder / f'{y}.dat', sep=r'\s+', usecols=[0, 1, 2, 6, 7, 8, 9],
                        names='event field clear t0 te u i'.split(), header=None)
        for col in d.columns[2:]:
            d[col] = pd.to_numeric(d[col], errors='coerce')
        d = d[d.field.str[:5].isin(['BLG01', 'BLG02', 'BLG03', 'BLG41', 'BLG42', 'BLG43'])]
        d['ts'] = d.te*d.u
        d['peak'] = d.i + 2.5 * np.log10(d.u)
        d = d.query('u < 0.20 and 1.5 <= ts <= 10 and clear == 1 and 13 < peak < 18.5 and 1 < i < 29')
        rows.append(d[d.event != 'KMT-2024-BLG-0001'])
    d = pd.concat(rows, ignore_index=True)
    d['code'] = 'KB' + d.event.str[6:8] + d.event.str[-4:]
    assert d.code.is_unique
    sources = [(f'{r.code}.tar.gz', f'{KMT}{r.event[4:8]}/data/{r.code}/pysis/pysis.tar.gz')
               for r in d.itertuples()]
    return d, catalog, sources


def shutter():
    folder = SCR / 'shutter'
    catalog = fetch('shutter', [(name, ECL + name) for name in ['ecl.dat', 'ident.dat']])
    a = pd.read_csv(folder / 'ecl.dat', sep=r'\s+', names='id i v p epoch d1 d2'.split(),
                    na_values='-')
    b = pd.read_csv(folder / 'ident.dat', sep=r'\s+', header=None, usecols=[0, 1],
                    names=['id', 'kind'])
    d = a.merge(b, validate='1:1').query("kind == 'NC' and i < 19.2 and d1 >= .45 and p < 25")
    return d, catalog, [('phot.tar.gz', ECL + 'phot.tar.gz')]


def lagrange():
    folder = SCR / 'lagrange'
    catalog = fetch('lagrange', [('k2.csv', K2_CATALOG), ('ps.csv', PS),
                                ('manifest.txt.gz', K2 + 'manifest.txt.gz')])
    x = pd.read_csv(folder / 'k2.csv').set_index('pl_name')
    x.update(pd.read_csv(folder / 'ps.csv').set_index('pl_name'))
    x = x[x.disposition.isin(['CANDIDATE', 'CONFIRMED'])].dropna(
        subset=['epic_hostname', 'pl_tranmid', 'pl_trandur', 'pl_orbper'])
    x = x[x.epic_hostname.str.match(r'^EPIC \d{9}$')].copy()
    x['epic'] = x.epic_hostname.str[-9:].astype(int)
    # Previously used K2 file identifiers in the project (as of e90b8d6).
    used = [200164267, 201437844, 211401787, 212628254, 212779563, 220709978, 228755638,
            247418783, 248777106, 249223471, 249706694, 249910734, 251279430]
    d = x[~x.epic.isin(used)].query(
        '0.55 < pl_orbper <= 5 and 0.95 <= pl_trandur and pl_trandur/24 < 0.065 * pl_orbper')
    ids = set(d.epic)
    sources = []
    with gzip.open(folder / 'manifest.txt.gz', 'rt') as stream:
        for path in stream:
            match = re.search(r'/(ktwo(\d{9})-c\d+_llc.fits)$', path.strip())
            if match and int(match.group(2)) in ids:
                sources.append((match.group(1), K2 + path.strip()))
    assert len(set(name for name, _ in sources)) == len(sources)
    mask = x[x.epic.isin(ids)].reset_index()
    mask.to_csv(ROOT / 'lagrange' / 'mask.csv', index=False)
    return d.reset_index(), catalog, sources


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('test', choices=['gain', 'lagrange', 'shutter'])
    parser.add_argument('--catalog-only', action='store_true')
    parser.add_argument('--remaining', action='store_true')
    args = parser.parse_args()
    if args.remaining and args.test != 'gain':
        parser.error('--remaining requires gain')
    d, manifest, sources = globals()[args.test]()
    print(len(d), 'selections', len(sources), 'photometry files', flush=True)
    output = ROOT / args.test
    d.to_csv(output / 'selection.csv', index=False)
    if args.test == 'gain':
        # See gain/conventions.md for the archive interruption before scoring.
        sources = sources[130:] if args.remaining else sources[:130]
        if args.remaining:
            output = output / 'more'
    if not args.catalog_only:
        manifest.extend(fetch(args.test, sources, args.remaining))
        pd.DataFrame(manifest).to_csv(output / 'files.csv', index=False)


if __name__ == '__main__':
    main()
