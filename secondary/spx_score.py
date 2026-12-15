"""Compare the B component to colour-transferred control spectra."""
import hashlib
import sys
import xml.etree.ElementTree as ET
import requests
import numpy as np
import pandas as pd
from astropy.io import fits
from forecast import thermal, GRID
from spx_data import ID, ROOT, SCR
from stellar import target

sys.path.insert(0, str(ROOT.parent / 'colour'))
import spectrum as control

ANCHOR = target().Ksmag
SCALE = 10**(.4 * (ANCHOR - 8.176))


def scatter(x):
    return 1.4826 * np.median(abs(x - np.median(x)))


def band_fraction():
    inputs = []
    for name, url, sha in [
            ('Ks.xml', 'https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=2MASS/2MASS.Ks',
             'ac4009af55a5dabbebfc04a40440075d41c36aceb78da3f240a314b8998ec7ac'),
            ('vega.fits', 'https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits',
             '60aebf5c193223f69061cd176d6309730c3210051fffad0dd6ad44475199ceaa')]:
        p = ROOT.parent / 'ring' / 'cache' / name
        if not p.exists():
            p = SCR / name
            if not p.exists():
                r = requests.get(url, timeout=(12, 70))
                r.raise_for_status()
                p.write_bytes(r.content)
        assert hashlib.sha256(p.read_bytes()).hexdigest() == sha
        inputs.append(p)
    xml = ET.parse(inputs[0])
    assert xml.find('.//{*}PARAM[@name="DetectorType"]').attrib['value'] == '1'
    lam, rsr = np.array([[float(e.text) for e in row] for row in xml.findall('.//{*}TR')]).T
    vega = fits.getdata(inputs[1], 1)
    fnu = np.interp(lam, vega['WAVELENGTH'], vega['FLUX']) * lam**2 / 2.99792458e18 * 1.e26
    norm = np.trapezoid(fnu * rsr / lam, lam) * 10**(-.4 * ANCHOR)
    out = {}
    for temp in GRID:
        val = thermal(lam / 1.e4, temp)
        out[temp] = np.trapezoid(val * rsr / lam, lam) / norm
    return out


KS = band_fraction()
QSTAR = 10**(-.4 * (9.859 + .327 - 7.321))
QOBS = pd.read_csv(ROOT.parent / 'companion' / 'robust.csv').iloc[0].star
Q = QSTAR / (QOBS - QSTAR)


def model(temp, wave, base, correct=True):
    # A thermal contribution at Ks reduces the adopted W3 photosphere. Solve
    # the linear normalization problem jointly with W3 to preserve both bands.
    fraction = KS[temp] if correct else 0.
    factor = 1. / (1. - fraction * Q)
    return base * (1. - factor * fraction) + factor * thermal(wave, temp)


def stars(v, det, version):
    if version == 'strict':
        v = v.copy()
        v['accepted'] &= (v.core>.97) & (v.scatter<2) & (v.dx.abs()<.3) & (v.dy.abs()<.3)
    a = control.pool(v, det)
    if version == 'no_bright_neighbour':
        a = a[a.id != '5189170557793054848'].copy()
    method = version if version in ('with_jk', 'with_apparent_K') else 'primary'
    d = pd.read_csv(ROOT / 'stellar.csv', dtype={'id': str})
    d = d[(d.kind == method) & (d['count'] == 250)].set_index('id')
    if version == 'blue10':
        subset = d.loc[a.id.unique()].nsmallest(10, 'bp_rp')
        a = a[a.id.isin(subset.index)].copy()
    correction = d.loc[ID, 'expected_kw2'] - a.id.map(d.expected_kw2)
    if version == 'uncorrected':
        correction *= 0.
    a['mJy'] *= 10**(.4 * correction) / SCALE
    return a


def extract(frame, det, release, version):
    sel = (frame.release == release) & (frame.det == det)
    good = frame.accepted.copy()
    if version in ('relaxed', 'fixed'):
        good = ((frame.snr > 10) & (frame.core > .90) & (frame.scatter < 4)
                & (frame.dx.abs() < .45) & (frame.dy.abs() < .45))
        if version == 'fixed':
            good &= frame.a_accepted & frame.fixed_mJy.notna()
    if version == 'strict':
        good &= (frame.core > .97) & (frame.scatter < 2) & (frame.dx.abs() < .3) & (frame.dy.abs() < .3)
    q = control.within(frame[sel & good], det).copy()
    if version == 'fixed':
        q['flux'] = q.fixed_mJy
    return q


def run():
    frame = pd.read_csv(ROOT / 'photometry.csv', dtype={'id': str})
    library = control.data()
    records, loo, forecasts, points = [], [], [], []
    rng = np.random.default_rng(20261215)
    for det in [5, 6]:
        for version in ['primary', 'uncorrected', 'with_jk', 'with_apparent_K', 'blue10','no_bright_neighbour',
                        'strict', 'relaxed', 'fixed']:
            v = stars(library, det, version)
            predict = control.spectrum(v, det)
            cf = []
            if version == 'primary':
                for name, g in v.groupby('id'):
                    other = control.spectrum(v[v.id != name], det)
                    t = control.within(g, det)
                    wave = t.wave.to_numpy()
                    base = other(wave)
                    ratio = np.median(t.mJy.to_numpy() / base)
                    cf.append(ratio)
                    rec = dict(id=name, det=det, n=len(t), ratio=ratio)
                    for temp in GRID:
                        z = model(temp, wave, t.mJy.to_numpy())
                        rec['injected_' + str(temp)] = np.median(z / base)
                    loo.append(rec)
            for release in ['dr1', 'qr3']:
                t = extract(frame, det, release, version)
                row = dict(det=det, release=release, version=version, controls=v.id.nunique(), n=len(t))
                records.append(row)
                if len(t) < control.MINIMUM:
                    continue
                wave, flux, noise = t.wave.to_numpy(), t.flux.to_numpy(), t.err_mJy.to_numpy()
                base = predict(wave)
                r = flux / base
                ratio = np.median(r)
                row.update(ratio=ratio, scatter=scatter(r), observed_mJy=np.median(flux),
                           photosphere_mJy=np.median(base), difference_mJy=np.median(flux - base))
                if version != 'primary':
                    continue
                for xi, f, b, key in zip(wave, flux, base, t.key):
                    points.append(dict(det=det, release=release, key=key, wave=xi, measured=f,
                                       photosphere=b, ratio=f/b))
                cf = np.asarray(cf)
                row.update(loo_scatter=scatter(cf), high_rank=1 + int((cf >= ratio).sum()),
                           loo_min=np.min(cf), loo_max=np.max(cf))
                # Conditional noise degradation. Preserve the observed wavelength
                # pattern. Use one nuisance amplitude per star and Gaussian pixel-
                # fit uncertainty for the target. No new data-quality filtering.
                noise_draw = rng.normal(size=(len(cf), 1000, len(wave))) * noise
                null = (cf[:, None, None] * base + noise_draw) / base
                cut = np.quantile(np.median(null, axis=2), .95)
                for temp in GRID:
                    vals = model(temp, wave, base)
                    raw = model(temp, wave, base, correct=False)
                    shifted = (model(temp, wave, cf[:, None, None] * base) + noise_draw) / base
                    pred = np.median(shifted, axis=2)
                    ctrl = [z['injected_' + str(temp)] for z in loo if z['det'] == det]
                    forecasts.append(dict(det=det, release=release, temp=temp, ks_fraction=KS[temp],
                        raw_mJy=np.median(raw - base), adjusted_mJy=np.median(vals - base),
                        ratio=np.median(vals/base), observed_ratio=ratio, n_ctrl=len(ctrl),
                        controls_at_or_below=int(np.sum(np.asarray(ctrl) <= ratio)),
                        sim_p05=np.quantile(pred, .05), sim_p95=np.quantile(pred, .95),
                        sim_at_or_below=np.mean(pred <= ratio), sim_cut95=cut,
                        sim_recovery=np.mean(pred > cut)))
    for name, rows in [('summary', records), ('loo', loo), ('tested', forecasts), ('spectra', points)]:
        pd.DataFrame(rows).to_csv(ROOT / (name + '.csv'), index=False, float_format='%.9g')
    print(pd.DataFrame(records).round(4).to_string(index=False))


if __name__ == '__main__':
    run()
