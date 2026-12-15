"""Rebuild the two-minute MIT target intersection and FFI observing intervals.

Run python schedule.py. Times are JD TDB minus 2457000, without light travel
correction or edge trimming. FFI windows do not guarantee two-minute coverage.
"""
import gzip
import hashlib
import time
from pathlib import Path
from urllib.parse import urljoin

import pandas as pd
import requests
from astropy.time import Time
from astropy.utils import iers

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
INDEX = 'https://tess.mit.edu/public/target_lists/target_lists.html'
TIMES = 'https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv'
SECTORS = range(1, 107)
FIELDS = ['tic', 'sector', 'Camera', 'CCD', 'RA', 'Dec', 'Tmag']


def cached(name, url):
    for folder in (SCR, ROOT.parent / 'sync/cache', ROOT.parent / 'footprints/scratch'):
        path = folder / name
        if path.is_file():
            return path
    time.sleep(0.5)
    r = requests.get(url, timeout=(15, 80))
    r.raise_for_status()
    if url not in (INDEX, TIMES):
        assert b'TICID' in r.content[:1500]
    path = SCR / name
    path.write_bytes(r.content)
    return path


def run():
    SCR.mkdir(exist_ok=True)
    iers.conf.auto_download = False
    html = cached('target_lists.html', INDEX).read_text(encoding='utf-8')
    raw = pd.read_csv(cached('sectorsq.txt', TIMES), comment='#').rename(columns={'Sector': 'sector'})
    raw = raw.loc[raw.sector.isin(SECTORS), ['sector', 'Orbit', 'Start Time', 'End Time']]
    bad = raw['End Time'] <= raw['Start Time']
    assert raw.loc[bad].values.tolist() == [[26, 60, '2020-06-22 14:59:16', '1971-12-31 00:00:00']]
    spans = raw.loc[~bad].copy()
    assert set(spans.sector) == set(SECTORS)
    for key, col in [('start', 'Start Time'), ('end', 'End Time')]:
        stamp = Time(spans[col].to_list(), format='iso', scale='utc').tdb
        spans[key] = (stamp.jd1 - 2457000.) + stamp.jd2
    assert (spans.start < spans.end).all() and not (spans.start < spans.end.shift()).any()

    paths, early, late = {}, set(), set()
    for sector in SECTORS:
        rel = f'2m/all_targets_S{sector:03d}_v1.csv'
        assert rel in html
        url = urljoin(INDEX, rel)
        path = cached(f'sector_{sector:03d}.csv', url)
        paths[sector] = path, url
        tic = pd.read_csv(path, comment='#', usecols=['TICID']).TICID
        assert tic.is_unique and tic.notna().all()
        (early if sector <= 69 else late).update(tic)
    common = sorted(early & late)
    manifest, tables = [], []
    for sector, (path, url) in paths.items():
        targets = pd.read_csv(path, comment='#').rename(columns={'TICID': 'tic'})
        kept = targets.loc[targets.tic.isin(common)].copy()
        kept['sector'] = sector
        tables.append(kept[FIELDS])
        rows = raw.loc[raw.sector == sector]
        # Per-sector hash covers every original UTC row including exclusions, no header, LF endings.
        data = rows.to_csv(index=False, header=False, lineterminator='\n').encode()
        excluded = rows.loc[bad.loc[rows.index]]
        note = ' | '.join(f'Orbit {o} end {b} <= start {a} UTC'
                          for _, o, a, b in excluded.itertuples(index=False, name=None))
        manifest.append(dict(sector=sector, source=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                             times_source=TIMES, times_sha256=hashlib.sha256(data).hexdigest(),
                             segments=len(rows) - len(excluded), excluded=note,
                             targets=len(targets), retained=len(kept)))
    sources = pd.DataFrame(manifest)
    output = ROOT / 'lists.csv'
    if output.exists():
        pd.testing.assert_frame_equal(pd.read_csv(output, keep_default_na=False), sources)
    table = pd.concat(tables, ignore_index=True).sort_values(['tic', 'sector'])
    assert len(table) == sources.retained.sum() and len(spans) == sources.segments.sum()
    assert not table.duplicated(['tic', 'sector']).any()
    sources.to_csv(output, index=False, lineterminator='\n')
    spans[['sector', 'start', 'end']].to_csv(ROOT / 'intervals.csv', index=False, lineterminator='\n')
    with gzip.GzipFile(SCR / 'targets.csv.gz', 'wb', compresslevel=5, mtime=0) as f:
        table.to_csv(f, index=False, lineterminator='\n', float_format='%.12g')
    print(len(early), 'early TICs,', len(late), 'late TICs,', len(common), 'common TICs,',
          len(table), 'star-sectors,', len(spans), 'intervals')


if __name__ == '__main__':
    run()
