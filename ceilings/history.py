"""Recheck the six TIC 401422330 flares in sectors 42 and 43 only.

Run python history.py. All amplitudes and spans are fractions of quiescent
flux. The two reductions use the same photons. Dates use the barycentric
TDB coordinate. No peak is re-centred. This is a retrospective check.
The line and pre columns compare a clipped two-sided trend to an earlier
median. Sigma combines a single-sample noise floor and a block jackknife.
Peak centroid residuals are moment shifts within the aperture, not sky
localizations. Their z values use residual MAD scaled to Gaussian sigma.
"""
import hashlib
from pathlib import Path

import numpy as np
import pandas as pd
import requests
from astropy.io import fits
from astropy.time import Time

ROOT = Path(__file__).resolve().parent
CACHE = ROOT / 'scratch/history'
TIC = 401422330
CATALOG = 'https://zenodo.org/records/14179313/files/Table3_flare_catalog.csv'
FILES = {
    42: ('tess2021232031932-s0042-0000000401422330-0213-s_lc.fits',
         '5790791e9d1377a20f3e87bfc41abb49a1586b8ab69c3e30398e190695e21236'),
    43: ('tess2021258175143-s0043-0000000401422330-0214-s_lc.fits',
         'e5540f0571783a597bcf1cce37e56578ab185d6c7fb02f4b21b34d3f0d6b86e0')
}


def fetch(url, digest, algorithm='sha256'):
    path = CACHE / url.rsplit('/', 1)[-1]
    if not path.exists():
        response = requests.get(url, timeout=100)
        response.raise_for_status()
        path.write_bytes(response.content)
    assert hashlib.new(algorithm, path.read_bytes()).hexdigest() == digest
    return path


def mad(a):
    return 1.4826 * np.median(np.abs(a - np.median(a)))


def line(x, y):
    use = np.isfinite(y)
    for _ in range(4):
        coeff = np.polyfit(x[use], y[use], 1)
        r = y - np.polyval(coeff, x)
        use = abs(r - np.median(r[use])) <= 4 * mad(r[use])
    return np.polyfit(x[use], y[use], 1)


def measure(data, peak, name, good):
    x = (data['TIME'] - peak) * 1440
    j = np.nanargmin(abs(x))
    assert abs(x[j]) < .001 and good[j-3:j+4].all()
    assert np.all(np.diff(data['CADENCENO'][j-3:j+4]) == 1)
    # Omit the rise and decay. Delete one ten-minute block at a time to
    # estimate baseline uncertainty in the presence of correlated variability.
    use = good & (((x >= -120) & (x <= -12)) | ((x >= 60) & (x <= 120)))
    pre = good & (x >= -60) & (x <= -10)
    y = data[name].astype(float)
    u, v = x[use], y[use]
    groups = np.floor((u + 1.) / 10.)
    fit = line(u, v)
    base = np.polyval(fit, x)
    delete = [line(u[groups != k], v[groups != k])[1] for k in np.unique(groups)]
    base_err = np.std(delete) * np.sqrt(len(delete) - 1)
    amp = y / base - 1
    formal = data[name + '_ERR'][j] / base[j]
    scatter = mad(amp[use])
    sigma = np.hypot(max(scatter, formal), (1 + amp[j]) * base_err / base[j])
    # Give a flat top its best chance over all four-point runs containing j.
    window = min((amp[k:k+4] for k in range(j-3, j+1)), key=np.ptp)
    result = dict(line=amp[j], pre=y[j] / np.median(y[pre]) - 1,
                  formal=formal, scatter=scatter, sigma=sigma,
                  min_span4=np.ptp(window), min4=np.min(window))
    if name == 'SAP_FLUX':
        result['peak_eps'] = y[j]
        for col in ['SAP_BKG', 'POS_CORR1', 'POS_CORR2', 'MOM_CENTR1', 'MOM_CENTR2']:
            arr = data[col].astype(float)
            resid = arr - np.polyval(line(u, arr[use]), x)
            key = col.lower().removeprefix('sap_')
            result[key + '_z'] = resid[j] / mad(resid[use])
            if col.startswith('MOM'):
                result[key + '_pix'] = resid[j]
    return result


def run():
    CACHE.mkdir(parents=True, exist_ok=True)
    cat = ROOT.parent / 'footprints/scratch/Table3_flare_catalog.csv'
    digest = '027115b261503f895f1cee94c0f4246c'
    if not cat.exists():
        cat = fetch(CATALOG, digest, 'md5')
    assert hashlib.md5(cat.read_bytes()).hexdigest() == digest
    all_events = pd.read_csv(cat)
    peaks = pd.read_csv(ROOT / 'peaks.csv')
    peaks = peaks[(peaks.tic == TIC) & peaks.sector.isin(FILES)]
    rows = []
    for sec, (file, sha) in FILES.items():
        url = f'https://stpubdata.s3.amazonaws.com/tess/public/tid/s{sec:04d}/0000/0004/0142/2330/{file}'
        with fits.open(fetch(url, sha), memmap=False) as hd:
            h = hd[0].header
            assert h['TICID'] == TIC and h['SECTOR'] == sec
            assert abs(hd[1].header['TIMEDEL'] * 86400 - 120) < .1
            d = hd[1].data
            good = (d['QUALITY'] == 0) & np.isfinite(d['TIME'] + d['SAP_FLUX'] + d['PDCSAP_FLUX'])
            # Also check every uninterrupted four-cadence run, catalogue or not.
            four = np.lib.stride_tricks.sliding_window_view
            ok = four(good, 4).all(1) & (d['CADENCENO'][3:] - d['CADENCENO'][:-3] == 3)
            top = {}
            for name in ['SAP_FLUX', 'PDCSAP_FLUX']:
                y = d[name].astype(float)
                top[name] = four(y, 4)[ok].min(1).max() / np.median(y[good]) - 1
            events = all_events[(all_events.TIC == TIC) & (all_events.sector == sec)]
            for e in events.itertuples():
                chosen = ((peaks.sector == sec) & (peaks.peak_time == e.peak_time)).any()
                row = dict(tic=TIC, sector=sec, camera=h['CAMERA'], ccd=h['CCD'],
                           tmag=h['TESSMAG'], crowd=hd[1].header['CROWDSAP'],
                           date_tdb=Time(2457000 + e.peak_time, format='jd', scale='tdb').iso[:10],
                           peak_time=e.peak_time, selected=chosen, catalogue=e.amplitude)
                for tag, name in [('sap', 'SAP_FLUX'), ('pdc', 'PDCSAP_FLUX')]:
                    result = measure(d, e.peak_time, name, good)
                    result['sector_max_floor4'] = top[name]
                    row.update({tag + '_' + k: v for k, v in result.items()})
                rows.append(row)
    table = pd.DataFrame(rows)
    assert len(table) == 6 and table.selected.sum() == len(peaks) == 3
    table.to_csv(ROOT / 'history.csv', index=False, float_format='%.10g', lineterminator='\n')
    print(table[table.selected].T.to_string())


if __name__ == '__main__':
    run()
