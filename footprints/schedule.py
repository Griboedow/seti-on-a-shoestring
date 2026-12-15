"""Join early catalogue IDs to MIT two-minute targets and FFI observing intervals.

start/end are JD TDB minus 2457000, without a light-time correction or edge trim.
FFI segments approximate time coverage. Individual two-minute samples may be absent.
"""
import gzip
import hashlib
import time
from urllib.parse import urljoin

import pandas as pd
import requests
from astropy.time import Time
from astropy.utils import iers

from events import ROOT, SCR, events

INDEX = 'https://tess.mit.edu/public/target_lists/target_lists.html'
TIMES = 'https://tess.mit.edu/public/files/TESS_FFI_observation_times.csv'
PRIOR = ROOT.parent / 'sync' / 'cache'
SECTORS = range(70, 107)


def cached(name, url, reuse=False):
    p = SCR / name
    if reuse and (PRIOR / name).is_file():
        return PRIOR / name
    if not p.exists():
        time.sleep(0.5)
        r = requests.get(url, timeout=(15, 80))
        r.raise_for_status()
        assert b'TICID' in r.content[:1500] or url in (INDEX, TIMES)
        p.write_bytes(r.content)
    return p


def run():
    iers.conf.auto_download = False
    ids = pd.read_csv(events(), usecols=['TIC']).TIC.unique()
    html = cached('target_lists.html', INDEX).read_text(encoding='utf-8')
    timing = cached('sectorsq.txt', TIMES, reuse=True)
    spans = pd.read_csv(timing, comment='#').rename(columns={'Sector': 'sector'})
    spans = spans[spans.sector.isin(SECTORS)].copy()
    assert set(spans.sector) == set(SECTORS)
    for key, col in [('start', 'Start Time'), ('end', 'End Time')]:
        stamp = Time(spans[col].to_list(), format='iso', scale='utc').tdb
        spans[key] = (stamp.jd1 - 2457000.) + stamp.jd2
    assert (spans.start < spans.end).all() and not (spans.start < spans.end.shift()).any()
    manifest, visits = [], []
    for sector in SECTORS:
        rel = f'2m/all_targets_S{sector:03d}_v1.csv'
        assert rel in html
        url = urljoin(INDEX, rel)
        path = cached(f'sector_{sector:03d}.csv', url, reuse=sector <= 96)
        targets = pd.read_csv(path, comment='#').rename(columns={'TICID': 'tic'})
        assert targets.tic.is_unique
        selected = targets.loc[targets.tic.isin(ids)].copy()
        selected['sector'] = sector
        rows = spans[spans.sector == sector]
        # Hash only this sector's UTC rows, without a header, using LF line endings.
        raw = rows[['sector', 'Orbit', 'Start Time', 'End Time']].to_csv(
            index=False, header=False, lineterminator='\n').encode()
        manifest.append(dict(sector=sector, source=url, sha256=hashlib.sha256(path.read_bytes()).hexdigest(),
                             times_source=TIMES, times_sha256=hashlib.sha256(raw).hexdigest(),
                             segments=len(rows), targets=len(selected)))
        visits.append(selected.merge(rows[['sector', 'start', 'end']], on='sector'))
    sources = pd.DataFrame(manifest)
    output = ROOT / 'lists.csv'
    if output.exists():
        pd.testing.assert_frame_equal(pd.read_csv(output), sources)
    table = pd.concat(visits, ignore_index=True)
    assert len(table) == (sources.targets * sources.segments).sum()
    assert not table.duplicated(['tic', 'sector', 'start']).any()
    columns = ['tic', 'sector', 'Camera', 'CCD', 'RA', 'Dec', 'Tmag', 'start', 'end']
    sources.to_csv(output, index=False, lineterminator='\n')
    body = table[columns].sort_values(['tic', 'sector', 'start']).to_csv(
        index=False, lineterminator='\n', float_format='%.12g').encode()
    (ROOT / 'visits.csv.gz').write_bytes(gzip.compress(body, mtime=0))
    print(len(ids), 'catalogue stars,', table.tic.nunique(), 'scheduled,',
          sources.targets.sum(), 'star-sectors,', len(table), 'segments')


if __name__ == '__main__':
    run()
