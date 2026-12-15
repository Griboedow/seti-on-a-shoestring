"""Read a 13-exposure TESS cutout from MAST on AWS in sectors 1-19.

The time argument and returned start/time/end are spacecraft TDB days from
JD 2457000. See ffi.md for the mask, coordinates and gap conventions.
"""
import bisect
import hashlib
import io
import json
import os
from pathlib import Path
import threading
from concurrent.futures import ThreadPoolExecutor
from xml.etree import ElementTree

import numpy as np
import requests
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from astropy.wcs import WCS
from astropy.wcs.wcs import NoConvergence
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / 'scratch/ffi'
BUCKET = 'https://stpubdata.s3.amazonaws.com/'
LOCAL = threading.local()
SIDE = 21
BLOCK = 2880


def _client():
    if not hasattr(LOCAL, 'session'):
        s = requests.Session()
        retry = Retry(total=4, backoff_factor=.6, status_forcelist=[429, 500, 502, 503, 504])
        s.mount('https://', HTTPAdapter(max_retries=retry))
        LOCAL.session = s
    return LOCAL.session


def _save(path, data):
    p = path.with_suffix(f'.{os.getpid()}.{threading.get_ident()}.tmp')
    p.write_bytes(data)
    p.replace(path)


def _list(prefix, folders=False):
    path = CACHE / (prefix.strip('/').replace('/', '_') + '.json')
    if path.exists():
        return json.loads(path.read_text())
    params = {'list-type': 2, 'prefix': prefix}
    if folders:
        params['delimiter'] = '/'
    r = _client().get(BUCKET, params=params, timeout=(15, 50))
    r.raise_for_status()
    xml = ElementTree.fromstring(r.content)
    assert xml.findtext('{*}IsTruncated') == 'false'
    key = './{*}CommonPrefixes/{*}Prefix' if folders else './{*}Contents/{*}Key'
    items = sorted(e.text for e in xml.findall(key))
    _save(path, json.dumps(items).encode())
    return items


def _range(url, start, size, etag=None):
    last = start + size - 1
    headers = {'Range': f'bytes={start}-{last}', 'Accept-Encoding': 'identity'}
    if etag:
        headers['If-Match'] = etag
    # Never read the response body if a server ignores the byte range.
    with _client().get(url, headers=headers, stream=True, timeout=(15, 60)) as r:
        r.raise_for_status()
        match = r.headers.get('Content-Range', '').split('/')
        if r.status_code != 206 or match[0] != f'bytes {start}-{last}':
            raise OSError('MAST returned an unexpected byte range')
        data = r.content
        if len(data) != size:
            raise OSError('Incomplete FFI range')
        return data, int(match[1]), r.headers['ETag']


def _meta(key):
    url = BUCKET + key
    path = CACHE / (key.split('/')[-1] + '.json')
    if path.exists():
        record = json.loads(path.read_text())
        raw = record['headers'].encode('ascii')
        total, tag = record['length'], record['etag']
    else:
        raw, total, tag = _range(url, 0, 7*BLOCK)
        # A rare longer header can extend beyond the usual seven blocks.
        while sum(raw[i:i+8] == b'END     ' for i in range(0, len(raw), 80)) < 2:
            if len(raw) >= 16*BLOCK:
                raise ValueError('Invalid FITS headers')
            raw += _range(url, len(raw), BLOCK, tag)[0]
    stream = io.BytesIO(raw)
    p = fits.Header.fromfile(stream)
    h = fits.Header.fromfile(stream)
    first = stream.tell()
    if not path.exists():
        _save(path, json.dumps(dict(headers=raw[:first].decode('ascii'), length=total, etag=tag)).encode())
    assert p['NAXIS'] == 0 and p['NEXTEND'] == 2 and h['BITPIX'] == -32
    assert h['IMAGTYPE'].strip().lower() == 'cal' and not h['BACKAPP']
    assert h['BUNIT'].strip() == 'electrons/s' and h['TIMESYS'] == 'TDB'
    assert h['BJDREFI'] == 2457000 and h['BJDREFF'] == 0 and h['NAXIS'] == 2
    assert h.get('BSCALE', 1) == 1 and h.get('BZERO', 0) == 0
    start, end = [h[k] - h['BARYCORR'] for k in ('TSTART', 'TSTOP')]
    return dict(url=url, first=first, total=total, tag=tag, h=h, raw=raw[:first],
                index=p['FFIINDEX'], start=start, end=end, time=(start+end)/2)


def _select(sector, camera, ccd, tdb, pool):
    # Filename UTC stamps only bracket the requested time. The actual choice
    # uses both FITS endpoints minus the reference-pixel light-time correction.
    prefix = f'tess/public/ffi/s{sector:04d}/'
    days = [d for y in _list(prefix, True) for d in _list(y, True)]
    if not days:
        raise FileNotFoundError(prefix)
    with iers.conf.set_temp('auto_download', False):
        utc = Time(2457000., tdb-900/86400, scale='tdb', format='jd').utc
        stamp = utc.strftime('%Y%j%H%M%S')
    dates = [''.join(d.split('/')[-3:-1]) for d in days]
    lo = min(bisect.bisect_left(dates, stamp[:7]), len(days)-1)
    hi = lo + 1
    records = {}
    pending = [lo]
    while True:
        for day in pending:
            for k in _list(days[day] + f'{camera}-{ccd}/'):
                if k.endswith('-s_ffic.fits'):
                    records[k.split('/')[-1][4:17]] = k
        keys = sorted(records)
        j = bisect.bisect_left(keys, stamp)
        left, right = max(0, j-7), min(len(keys), j+7)
        candidates = []
        while True:
            block = pool.map(_meta, [records[key] for key in keys[left:right]])
            candidates = [m for m in block if m['h']['NUM_FRM'] == 900 and
                          abs((m['end']-m['start'])*86400-1800) < 3]
            candidates.sort(key=lambda m: m['time'])
            center = min(range(len(candidates)), key=lambda k: abs(candidates[k]['time']-tdb), default=0)
            before, after = center, len(candidates)-center-1
            if before < 6 and left:
                left = max(0, left-7)
            elif after < 6 and right < len(keys):
                right = min(len(keys), right+7)
            else:
                break
        pending = []
        if (before < 6 or j == 0) and lo > 0:
            lo -= 1
            pending.append(lo)
        if (after < 6 or j == len(keys)) and hi < len(days):
            pending.append(hi)
            hi += 1
        if not pending:
            if not candidates:
                raise LookupError('No full 30-minute FFIs')
            return [candidates[i] if 0 <= i < len(candidates) else None
                    for i in range(center-6, center+7)]


def _blank():
    a = np.full((SIDE, SIDE), np.nan, dtype='f4')
    return dict(flux=a, err=a.copy(), mask=np.ones_like(a, bool), time=np.nan, start=np.nan,
                end=np.nan, quality=-1, index=-1, barycorr=np.nan, x=np.nan, y=np.nan,
                x0=-1, y0=-1, url='', sha256='', wcs='')


def _frame(m, camera, ccd, ra, dec, errors):
    out = _blank()
    if m is None:
        return out
    h = m['h']
    assert h['CAMERA'] == camera and h['CCD'] == ccd
    out.update({k: m[k] for k in ('url', 'time', 'start', 'end', 'index')})
    out.update(quality=h['DQUALITY'], barycorr=h['BARYCORR'])
    try:
        w = WCS(h, fix=False)
        if not w.has_celestial:
            return out
        x, y = w.all_world2pix([[ra, dec]], 0, quiet=False)[0]
    except (ValueError, NoConvergence):
        return out
    if not np.isfinite(x+y):
        return out
    x0, y0 = round(x)-SIDE//2, round(y)-SIDE//2
    nx, ny = h['NAXIS1'], h['NAXIS2']
    # FITS science bounds are inclusive and one-based. Exclude collateral pixels.
    a, b = max(x0, h['SCCSA']-1), min(x0+SIDE, h['SCCED'])
    c, d = max(y0, h['SCIROWS']-1), min(y0+SIDE, h['SCIROWE'])
    if b <= a or d <= c:
        return out
    # Keep the full SIP distortion, translated to the cutout coordinate system.
    copy = h.copy()
    copy['CRPIX1'] -= x0
    copy['CRPIX2'] -= y0
    header = WCS(copy, fix=False).to_header(relax=True).tostring()
    out.update(x=x-x0, y=y-y0, x0=x0, y0=y0, wcs=header)
    pixels = ((nx*ny*4 + BLOCK-1)//BLOCK)*BLOCK
    # The uncertainty plane is the final same-sized IMAGE extension.
    second = m['total'] - pixels
    header_len = second - m['first'] - pixels
    assert 0 < header_len <= 16*BLOCK and header_len % BLOCK == 0
    digest = hashlib.sha256(m['raw'])
    name = m['url'].split('/')[-1] + '-' + hashlib.sha256(m['tag'].encode()).hexdigest()[:12]
    for label, base in [('flux', m['first']), ('err', second)]:
        if label == 'err' and not errors:
            continue
        path = CACHE / f'{name}_{x0}_{y0}_{label}.bin'
        if not path.exists():
            if label == 'err':
                raw = _range(m['url'], second-header_len, header_len, m['tag'])[0]
                eh = fits.Header.fromstring(raw)
                assert eh['EXTNAME'].strip().lower().endswith('uncert') and eh['BITPIX'] == -32
                assert (eh['NAXIS1'], eh['NAXIS2']) == (nx, ny)
                assert eh.get('BSCALE', 1) == 1 and eh.get('BZERO', 0) == 0
            start = base + (nx*c+a)*4
            size = ((d-c-1)*nx + b-a)*4
            buf = _range(m['url'], start, size, m['tag'])[0]
            data = np.ndarray((d-c, b-a), '>f4', buffer=buf, strides=(nx*4, 4))
            _save(path, data.tobytes())
        data = path.read_bytes()
        digest.update(data)
        out[label][c-y0:d-y0, a-x0:b-x0] = np.frombuffer(data, '>f4').reshape(d-c, b-a)
    out['sha256'] = digest.hexdigest()
    out['mask'] = ~np.isfinite(out['flux'])
    if errors:
        out['mask'] |= ~np.isfinite(out['err']) | (out['err'] <= 0)
    return out


def cutout(sector, camera, ccd, tdb, ra, dec, errors=True, workers=4):
    """Return NumPy arrays with exposure axis first. The nearest frame is row 6."""
    sector, camera, ccd = map(int, (sector, camera, ccd))
    if not (1 <= sector <= 19 and 1 <= camera <= 4 and 1 <= ccd <= 4):
        raise ValueError('Expected sector 1-19 and camera/CCD 1-4')
    if not np.isfinite([tdb, ra, dec]).all() or abs(dec) > 90:
        raise ValueError('Invalid coordinates or time')
    CACHE.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=min(4, workers)) as pool:
        files = _select(sector, camera, ccd, float(tdb), pool)
        frames = list(pool.map(lambda m: _frame(m, camera, ccd, ra, dec, errors), files))
    return {k: np.asarray([frame[k] for frame in frames]) for k in frames[0]}
