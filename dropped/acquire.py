"""Kepler DR25 long-cadence target pixel downloads. No measurements are scored here."""
from concurrent.futures import ThreadPoolExecutor
import gzip
import hashlib
import io
import json
from pathlib import Path
import sys
import time

from astropy.io import fits
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCRATCH = ROOT / 'scratch'
BASE = 'https://stpubdata.s3.amazonaws.com/kepler/public/target_pixel_files'
TAGS = dict(enumerate('''2009259160929 2009350155506 2010078095331 2010174085026
2010265121752 2010355172524 2011073133259 2011177032512 2011271113734 2012004120508
2012088054726 2012179063303 2012277125453 2013011073258 2013098041711 2013131215648'''.split(), 2))


def sample():
    meta = next(x for x in json.loads((ROOT.parent/'transits/manifest.json').read_text())
                if x['file'] == 'koi.csv.gz')
    SCRATCH.mkdir(exist_ok=True)
    file = SCRATCH/meta['file']
    if not file.exists():
        r = requests.get(meta['url'], timeout=60)
        r.raise_for_status()
        assert hashlib.sha256(r.content).hexdigest() == meta['sha256_uncompressed']
        file.write_bytes(gzip.compress(r.content))
    raw = gzip.decompress(file.read_bytes())
    assert hashlib.sha256(raw).hexdigest() == meta['sha256_uncompressed']
    d = pd.read_csv(io.BytesIO(raw))
    d = d[(d.koi_disposition == 'CONFIRMED') & d.koi_period.between(1, 30) &
          d.koi_duration.between(1.5, 10) & (d.koi_impact < .9) & (d.koi_model_snr >= 100)]
    d = d.sort_values(['koi_model_snr', 'kepoi_name'], ascending=[False, True])
    d = d.drop_duplicates('kepid').sort_values('kepid')
    assert len(d) == 199 and 5792202 not in set(d.kepid)
    return d[['kepid','kepoi_name','kepler_name','koi_period','koi_time0bk','koi_duration',
              'koi_depth','koi_impact','koi_model_snr']]


def path(kic, q):
    return SCRATCH / f'{kic}_{q:02d}.fits.gz'


def url(kic, q):
    sid = f'{kic:09d}'
    return f'{BASE}/{sid[:4]}/{sid}/kplr{sid}-{TAGS[q]}_lpd-targ.fits.gz'


def fetch(kic, q):
    out = path(kic,q)
    info = dict(kepid=kic, quarter=q)
    for attempt in range(3):
        try:
            if not out.exists():
                time.sleep(1.25)
                with requests.get(url(kic, q), stream=True, timeout=(15, 70)) as r:
                    if r.status_code == 404:
                        return dict(**info, status='absent')
                    if r.status_code in (403, 429):
                        return dict(**info, status=str(r.status_code))
                    r.raise_for_status()
                    size = int(r.headers.get('Content-Length', 0))
                    if size > 8_000_000:
                        return dict(**info, status='size')
                    blob = r.content
                    if size and size != len(blob):
                        raise OSError('Incomplete archive file')
                if len(blob) > 8_000_000:
                    return dict(**info, status='size')
                gzip.decompress(blob)
                out.write_bytes(blob)
            head = fits.getheader(out, 0)
            assert int(head['KEPLERID']) == kic and head['QUARTER'] == q and head['DATA_REL'] == 25
            return dict(**info, status='ok', mag=float(head['KEPMAG']), channel=head['CHANNEL'],
                        size=out.stat().st_size, sha256=hashlib.sha256(out.read_bytes()).hexdigest())
        except (requests.RequestException, OSError, EOFError) as error:
            if attempt == 2:
                return dict(**info, status=type(error).__name__)
            time.sleep(4 * (attempt+1))


def star(key):
    kic, later, keep = key
    rows = []
    for q in (range(10,18) if later else range(2,10)):
        if not keep:
            rows.append(dict(kepid=kic, quarter=q, status='mag_skip'))
            continue
        r = fetch(kic, q)
        if r['status'] == 'ok' and not (12.5 <= r['mag'] <= 16.5):
            r['status'] = 'magnitude'
            keep = False
        rows.append(r)
        if r['status'] == '429':
            raise RuntimeError('Archive rate limit, stop and resume later')
    return rows


def main(later):
    cat = sample()
    if later:
        early = pd.read_csv(ROOT / 'early_files.csv')
        skip = set(early.loc[early.status == 'magnitude','kepid'])
    else:
        cat.to_csv(ROOT/'hosts.csv', index=False)
        skip = set()
    stage = 'late' if later else 'early'
    rows = []
    with ThreadPoolExecutor(2) as pool:
        for i, batch in enumerate(pool.map(star, [(k, later, k not in skip) for k in cat.kepid])):
            rows.extend(batch)
            if i % 10 == 0:
                print(stage, i+1, pd.Series([r['status'] for r in rows]).value_counts().to_dict(),
                      flush=True)
                pd.DataFrame(rows).to_csv(SCRATCH/f'{stage}_progress.csv',index=False)
    df = pd.DataFrame(rows)
    print(df.status.value_counts(), flush=True)
    df.to_csv(ROOT/f'{stage}_files.csv', index=False)


if __name__ == '__main__':
    main('--late' in sys.argv)
