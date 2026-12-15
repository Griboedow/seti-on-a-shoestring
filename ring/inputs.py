"""Load measured colours, the numerical stability grid and response curves."""
import hashlib
from pathlib import Path
import xml.etree.ElementTree as ET

from astropy.io import fits
import numpy as np
import pandas as pd
import requests
from scipy.interpolate import RegularGridInterpolator

ROOT = Path(__file__).resolve().parent
CACHE = ROOT/'cache'
SCORES = ROOT.parent/'shortwave'/'hosts'/'scores.csv'
HOST = 1005873614080407296
WISE = 'https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/'
Q18 = 'https://raw.githubusercontent.com/saturnaxis/CBP_stability/cfc30980a0189a082b8ee0f244c388aeb6f789de/'
SOURCES = {
    'a_crit.txt': (Q18+'a_crit.txt','c9732ae6affe7f2ee16bc0afe13341185edb914bb800b98ac951356da53b9b13'),
    'Ks.xml': ('https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=2MASS/2MASS.Ks',
               'ac4009af55a5dabbebfc04a40440075d41c36aceb78da3f240a314b8998ec7ac'),
    'vega.fits': ('https://ssb.stsci.edu/trds/calspec/alpha_lyr_stis_011.fits',
                  '60aebf5c193223f69061cd176d6309730c3210051fffad0dd6ad44475199ceaa'),
    'RSR-W2.txt': (WISE+'RSR-W2.txt','b0a86a7e86b07713cecfe9c853292d56f19da6c385de45f6265b676cc1330f2a'),
    'RSR-W3.txt': (WISE+'RSR-W3.txt','8b22f32cc64d82aaf2fa3e7360cea220fc808c62823c5220b6c88b46c74bdb8b'),
    'RSR-W4.txt': (WISE+'RSR-W4.txt','4ca190e312c8eefba40f068e5443fe2e1a01389dfac03cc73ecf938aa38a7f8c'),
}


def resource(name):
    url, digest = SOURCES[name]
    p = CACHE/name
    shared = ROOT.parent/'infrared'/'data'/name
    if not p.exists() and shared.exists():
        p = shared
    if not p.exists():
        CACHE.mkdir(parents=True, exist_ok=True)
        response = requests.get(url,timeout=60)
        response.raise_for_status()
        if hashlib.sha256(response.content).hexdigest() != digest:
            raise ValueError(f'Check upstream version of {name} before using')
        p.write_bytes(response.content)
    assert hashlib.sha256(p.read_bytes()).hexdigest() == digest, name
    return p


def dynamics_grid():
    table = pd.read_csv(resource('a_crit.txt')).drop_duplicates()
    g = table.pivot(index='#mu', columns='eb',values='a_crit')
    assert g.shape == (51,81) and np.isfinite(g.values).all()
    return RegularGridInterpolator((g.index.to_numpy(),g.columns.to_numpy()),g.values)


def responses(w4_factor=1.):
    vega = fits.getdata(resource('vega.fits'),1)
    # Both WISE and SVO's 2MASS.Ks response specify photon counts.
    xml = ET.parse(resource('Ks.xml'))
    assert xml.find('.//{*}PARAM[@name="DetectorType"]').attrib['value']=='1'
    ks = np.array([[float(e.text) for e in row] for row in xml.findall('.//{*}TR')]).T
    for i in [0,2,3,4]:
        if i:
            wave,trans = np.loadtxt(resource(f'RSR-W{i}.txt'),usecols=(0,1)).T
            wave *= 1e4 * (w4_factor if i==4 else 1.)
        else:
            wave,trans = ks
        v = np.interp(wave,vega['WAVELENGTH'],vega['FLUX'])*1e7  # W m^-2 m^-1
        w = wave*1e-10
        x = w*trans
        yield w, x/np.trapezoid(v*x,w)


def photometry(match='bp_rp', independent=False):
    d = pd.read_csv(SCORES)
    star = d[d.id==HOST].iloc[0]
    pool = d[(d.id!=HOST)&d.primary&(d.w2mpro>7)&(d.w2sigmpro<.06)]
    controls = pool.iloc[np.argsort(abs(pool[match]-star[match]).values)[:35]]
    bands = ['w2mpro','w3mpro','w4mpro']
    obs = star[bands].to_numpy(dtype=float)
    colors = controls.Ksmag.to_numpy()[:,None]-controls[bands].to_numpy()
    med = np.median(colors,axis=0)
    mad = 1.4826*np.median(abs(colors-med),axis=0)
    errs = star[['w2sigmpro','w3sigmpro','w4sigmpro']].to_numpy(dtype=float)
    sigma = np.maximum(mad,np.sqrt(errs**2 + star.e_Ksmag**2 + .03**2))
    # Propagate catalogue noise and the minimum 0.03-mag scatter in quadrature.
    # Limit the common term to the empirical covariance of the controls.
    sm = max(0.,min(np.cov(colors.T)[0,1]-star.e_Ksmag**2,.03**2))
    common = star.e_Ksmag**2 + sm
    cov = np.diag(sigma**2-common)+common
    if independent:
        cov = np.diag(sigma**2)
    return dict(mag=obs, K=star.Ksmag, expected=star.Ksmag-med, cov=cov,
                plx=star.Plx, plx_err=star.e_Plx, median=med, mad=mad,
                sigma=sigma, empirical_correlation=np.corrcoef(colors.T),
                controls=controls.id.to_list())


if __name__ == '__main__':
    print('Interpolated ratio',float(dynamics_grid()((.27/.91,.0063))))
    print('Response lengths',[len(a) for a,b in responses()])
    print('Control colours',photometry()['median'])
