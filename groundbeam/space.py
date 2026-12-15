"""Download one 120 s SPOC light curve and measure a 30 s exposure bracket.

The AWS product prefix follows ../sync/archive.py. No other study's cache is
read or written. The input midpoint and TESS TIME use BJD TDB minus 2457000.
"""
import hashlib
import io
import os
from pathlib import Path
import threading
from xml.etree import ElementTree

from astropy.io import fits
import numpy as np
import requests
from requests.adapters import HTTPAdapter
from urllib3.util.retry import Retry

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / 'scratch/space'
BUCKET = 'https://stpubdata.s3.amazonaws.com/'
LOCAL = threading.local()
LOCKS = [threading.Lock() for _ in range(64)]
BANDS = {'sap': 'SAP_FLUX', 'pdc': 'PDCSAP_FLUX'}
DAY = 86400.


def _client():
    if not hasattr(LOCAL, 'session'):
        s = requests.Session()
        retry = Retry(total=4, backoff_factor=.8, status_forcelist=[429, 500, 502, 503, 504])
        s.mount('https://', HTTPAdapter(max_retries=retry))
        LOCAL.session = s
    return LOCAL.session


def _save(path, content):
    part = path.with_suffix(f'.{os.getpid()}.{threading.get_ident()}.tmp')
    part.write_bytes(content)
    part.replace(path)


def _acquire(tic, sector):
    ident = f'{tic:016d}'
    prefix = f'tess/public/tid/s{sector:04d}/' + '/'.join(ident[j:j+4] for j in range(0, 16, 4)) + '/'
    CACHE.mkdir(parents=True, exist_ok=True)
    listing = CACHE / f'list_{tic}_{sector}.xml'
    with LOCKS[hash((tic, sector)) % len(LOCKS)]:
        if not listing.exists():
            r = _client().get(BUCKET, params={'list-type': 2, 'prefix': prefix}, timeout=(15, 80))
            r.raise_for_status()
            doc = ElementTree.fromstring(r.content)
            if doc.findtext('{*}IsTruncated') != 'false':
                raise ValueError('Incomplete object listing')
            _save(listing, r.content)
        doc = ElementTree.fromstring(listing.read_bytes())
        products = {v.findtext('{*}Key'): v for v in doc.findall('{*}Contents')}
        keys = sorted(k for k in products if k.startswith(prefix) and k.endswith('-s_lc.fits'))
        if not keys:
            return None
        key = keys[-1]
        item = products[key]
        url, path = BUCKET + key, CACHE / key.split('/')[-1]
        if not path.exists():
            r = _client().get(url, timeout=(15, 80))
            r.raise_for_status()
            content = r.content
        else:
            content = path.read_bytes()
        etag = item.findtext('{*}ETag', '').strip('"')
        if len(content) != int(item.findtext('{*}Size')) or (
                len(etag) == 32 and hashlib.md5(content).hexdigest() != etag):
            raise OSError('Archive size or digest mismatch')
        if not path.exists():
            _save(path, content)
    return url, content


def _number(header, key):
    try:
        return float(header.get(key))
    except (TypeError, ValueError):
        return np.nan


def _series(data, btjd, out):
    t = data['TIME'].astype(float)
    cad = data['CADENCENO'].astype('i8')
    flags = data['QUALITY'].astype('i8')
    finite = np.flatnonzero(np.isfinite(t))
    if np.any(np.diff(t[finite]) <= 0):
        return 'nonmonotone'
    j = np.searchsorted(t[finite], btjd)
    if j == 0 or j == len(finite):
        return 'outside'
    left, right = finite[j-1:j+1]
    if right != left+1:
        return 'missing_time'
    if left == 0 or right+1 == len(t):
        return 'edge'
    idx = np.arange(left-1, right+2)
    out['nearest'] = int(np.argmin(abs(t[idx]-btjd)))
    for k, i in enumerate(idx):
        out.update({f'time{k}': t[i], f'cad{k}': int(cad[i]), f'quality{k}': int(flags[i])})
    if not np.all(np.isfinite(t[idx])) or np.any(np.diff(cad[idx]) != 1):
        return 'cadence_gap'
    if np.any(abs(np.diff(t[idx])*DAY-120) > 3 + 1e-6):
        return 'cadence_gap'
    if np.any(flags[idx] != 0):
        return 'quality'
    if min(btjd-t[left], t[right]-btjd)*DAY < 15 - 1e-6:
        return 'not_bracketed'

    hours = (t-btjd)*24
    before = (hours >= -6-1e-10) & (hours <= -1+1e-10)
    after = (hours >= 1-1e-10) & (hours <= 6+1e-10)
    for tag, col in BANDS.items():
        f, e = data[col].astype(float), data[col + '_ERR'].astype(float)
        clean = (flags == 0) & np.isfinite(t) & np.isfinite(f) & np.isfinite(e) & (e > 0)
        if not clean[idx].all():
            return f'{tag}_masked'
        a, b = f[before & clean], f[after & clean]
        out.update({tag+'_n_before': len(a), tag+'_n_after': len(b)})
        if min(len(a), len(b)) < 60:
            return f'{tag}_flanks'
        u, v = np.median(a), np.median(b)
        if min(u, v) <= 0:
            return f'{tag}_baseline'
        baseline = max(u, v)
        residual = np.r_[a-u, b-v]
        sigma = 1.4826*np.median(abs(residual-np.median(residual)))
        out.update({tag+'_before': u, tag+'_after': v, tag+'_scatter': sigma})
        lower = (f[idx]-2*np.maximum(e[idx], sigma))/baseline-1
        for k, i in enumerate(idx):
            out.update({f'{tag}{k}': f[i], f'e{tag}{k}': e[i], f'{tag}_lower{k}': lower[k]})
        out[tag+'_lower'] = min(lower[1:3])
    out['lower'] = min(out['sap_lower'], out['pdc_lower'])
    return 'ok'


def measure(r):
    """Return one flat record for a mapping or row with TIC, sector, btjd."""
    get = r.__getitem__ if hasattr(r, 'keys') else lambda key: getattr(r, key)
    tic, sector, btjd = int(get('TIC')), int(get('sector')), float(get('btjd'))
    out = dict(status='invalid_input', url='', sha256='', file='', tpf_url='', lower=np.nan,
               sap_lower=np.nan, pdc_lower=np.nan, ra=np.nan, dec=np.nan, crowd=np.nan,
               tmag=np.nan, teff=np.nan, camera=-1, ccd=-1)
    if tic <= 0 or not 1 <= sector <= 69 or not np.isfinite(btjd):
        return out
    try:
        found = _acquire(tic, sector)
        if found is None:
            return dict(out, status='not_listed')
        url, raw = found
        out.update(url=url, sha256=hashlib.sha256(raw).hexdigest(), file=url.split('/')[-1],
                   tpf_url=url.removesuffix('_lc.fits')+'_tp.fits')
        with fits.open(io.BytesIO(raw), memmap=False) as hd:
            h, b = hd[0].header, hd[1].header
            if int(h['TICID']) != tic or int(h['SECTOR']) != sector:
                return dict(out, status='wrong_target')
            if not abs(float(b['TIMEDEL'])*DAY-120) <= .1:
                return dict(out, status='wrong_cadence')
            if (b['BJDREFI'] != 2457000 or b['BJDREFF'] != 0 or b['TIMESYS'] != 'TDB'
                    or b['TIMEREF'] != 'SOLARSYSTEM' or b['TIMEPIXR'] != .5):
                return dict(out, status='wrong_clock')
            out.update(ra=_number(h, 'RA_OBJ'), dec=_number(h, 'DEC_OBJ'), crowd=_number(b, 'CROWDSAP'),
                       tmag=_number(h, 'TESSMAG'), teff=_number(h, 'TEFF'), camera=int(h['CAMERA']),
                       ccd=int(h['CCD']), flux_fraction=_number(b, 'FLFRCSAP'))
            if not out['crowd'] >= .8:
                return dict(out, status='crowding')
            out['status'] = _series(hd[1].data, btjd, out)
    except (requests.RequestException, OSError, ElementTree.ParseError, KeyError, ValueError, TypeError) as exc:
        out['status'] = 'error_' + type(exc).__name__
    return out
