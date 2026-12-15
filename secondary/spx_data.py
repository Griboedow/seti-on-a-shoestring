"""Collect SPHEREx D5 and D6 exposures toward the secondary."""
import csv
import hashlib
import io
import json
import sys
import time
from datetime import datetime, timezone
import requests
import numpy as np
import pandas as pd
from astropy.io import fits
from coverage import ROOT, SCR, epoch

ID = '6790307118467895040'
CENTER = '%.8f,%.8f' % epoch(2025.85)
SIA = 'https://irsa.ipac.caltech.edu/SIA'
SPX = SCR / 'spectral'
SPX.mkdir(exist_ok=True)


def plan(session):
    p = ROOT / 'selection.csv'
    if p.exists():
        return pd.read_csv(p, dtype={'id': str})
    rows = []
    for rel in ['dr1', 'qr3']:
        q = SPX / (rel + '.csv')
        if not q.exists():
            r = session.get(SIA, params={'COLLECTION': 'spherex_' + rel,
                            'POS': 'circle ' + CENTER.replace(',', ' ') + ' 0.00002',
                            'RESPONSEFORMAT': 'CSV'}, timeout=(15, 120))
            r.raise_for_status()
            assert r.content.startswith(b's_ra,')
            q.write_bytes(r.content)
            time.sleep(5.)
        for rec in csv.DictReader(q.read_text(encoding='utf-8').splitlines()):
            det = int(rec['energy_bandpassname'][-1])
            if det not in (5, 6):
                continue
            u = rec['access_url']
            assert u.startswith('https://irsa.ipac.caltech.edu/ibe/data/spherex/' + rel + '/level2/')
            rows.append(dict(id=ID, release=rel, det=det, mjd=float(rec['t_min']),
                             obs_id=rec['obs_id'], url=u))
    df = pd.DataFrame(rows).drop_duplicates(['release', 'det', 'obs_id'])
    df = df.sort_values(['release', 'det', 'mjd'], ascending=[True, False, True])
    groups = []
    for (rel, det), g in df.groupby(['release', 'det'], sort=False):
        n = min(len(g), 55 if rel == 'dr1' else 35)
        groups.append(g.iloc[np.rint(np.linspace(0, len(g) - 1, n)).astype(int)])
    out = pd.concat(groups).reset_index(drop=True)
    out['key'] = ['sec%03d' % i for i in out.index]
    out.to_csv(p, index=False)
    return out


def file_for(record):
    return SPX / (record.key + '.fits')


def collect(session, record):
    dest = file_for(record)
    if dest.exists():
        return
    with session.get(record.url, params={'center': CENTER, 'size': '.095'},
                     timeout=(15, 120), stream=True) as resp:
        resp.raise_for_status()
        raw = resp.raw.read(7_999_999, decode_content=True)
        assert raw.startswith(b'SIMPLE') and len(raw) < 7_999_999
        url = resp.url
    with fits.open(io.BytesIO(raw)) as h:
        assert abs(h['IMAGE'].header['MJD-BEG'] - record.mjd) < 1.e-4
        assert h['EPSF'].data['EPSF'].ndim == 3 and h['IMAGE'].data.shape == h['FLAGS'].data.shape
    meta = dict(key=record.key, url=url, sha256=hashlib.sha256(raw).hexdigest(), size=len(raw))
    dest.with_suffix('.json').write_text(json.dumps(meta))
    dest.with_suffix('.tmp').write_bytes(raw)
    dest.with_suffix('.tmp').replace(dest)
    print(datetime.now(timezone.utc).isoformat(timespec='seconds'), record.key, len(raw), flush=True)


def run():
    if '--scheduled' in sys.argv:
        start = datetime(2026, 12, 15, 5, 30, tzinfo=timezone.utc)
        while datetime.now(timezone.utc) < start:
            time.sleep(min(60., max(0., (start - datetime.now(timezone.utc)).total_seconds())))
    session = requests.Session()
    session.headers.update({'User-Agent': 'SETI-on-a-Shoestring/1.0 (SPHEREx stellar photometry)'})
    for rep in range(3):
        try:
            q = plan(session)
            break
        except requests.RequestException:
            if rep == 2:
                raise
            time.sleep(90.)
    print(q.groupby(['release', 'det']).size(), flush=True)
    for rep in range(3):
        for r in q.itertuples():
            if file_for(r).exists():
                continue
            if sum(p.stat().st_size for p in SPX.glob('sec*.fits')) > 765_000_000:
                raise RuntimeError('Spectral image budget reached')
            try:
                collect(session, r)
            except Exception as e:
                print('Failed', r.key, type(e).__name__, str(e)[:120], flush=True)
                time.sleep(45.)
                if isinstance(e, requests.HTTPError) and e.response.status_code in (403, 429, 503):
                    time.sleep(180.)
            time.sleep(7.)
    recs = [json.loads(file_for(r).with_suffix('.json').read_text())
            for r in q.itertuples() if file_for(r).exists()]
    pd.DataFrame(recs).to_csv(ROOT / 'manifest.csv', index=False)
    print('Retrieved', len(recs), 'out of', len(q), flush=True)


if __name__ == '__main__':
    run()
