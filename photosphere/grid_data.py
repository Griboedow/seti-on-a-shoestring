"""Passbands and stellar spectra for the rotation and colour checks."""
from sample import REPO, SCR, np, pd, save
from astropy.io import fits
import hashlib
import requests
import time

STSCI = 'https://ssb.stsci.edu/trds/grid/phoenix/'
SVO = 'https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID='
IRSA = 'https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/figures/'
TEMPERATURE = [2600, 2800, 3000, 3200, 3300, 3400, 3500, 3600, 3700, 3800]
SUBSOLAR = [3000, 3200, 3400, 3600]


def collect(name, url, reuse=None):
    p = SCR / name
    if not p.exists() and reuse is not None and reuse.exists():
        p.write_bytes(reuse.read_bytes())
    if not p.exists():
        for rep in range(3):
            try:
                r = requests.get(url, timeout=(15, 120))
                r.raise_for_status()
                assert 4000 < len(r.content) < 14_000_000
                p.write_bytes(r.content)
                print(name, len(r.content), flush=True)
                time.sleep(3.)
                break
            except Exception:
                if rep == 2:
                    raise
                time.sleep(45.)
    return dict(name=name, url=url, size=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest())


def run():
    rows = []
    for band in ['G','Gbp','Grp']:
        key = 'GAIA4.' + band
        rows.append(collect(key + '.xml', SVO + 'GAIA/' + key))
    for band in ['J','H','Ks']:
        rows.append(collect(band + '.xml', SVO + '2MASS/2MASS.'+band,
                            REPO / 'ring' / 'cache' / (band + '.xml')))
    p = REPO / 'companion' / 'data'
    for band in ('W2', 'W3'):
        fname = 'RSR-' + band + '.txt'
        rows.append(collect(fname, IRSA + fname, p / fname))
    vega = 'alpha_lyr_stis_011.fits'
    rows.append(collect(vega, 'https://ssb.stsci.edu/cdbs/calspec/' + vega, p / vega))
    for suffix, temps in [('m00',TEMPERATURE),('m05',SUBSOLAR)]:
        for temp in temps:
            label = 'phoenix'+suffix
            name = f'{label}_{temp}.fits'
            url = STSCI + label + '/' + name
            key = hashlib.sha256((url+'None').encode()).hexdigest()[:20]
            loc = REPO/'absorption'/'scratch'/'raw'/(key+'.bin')
            rows.append(collect(name, url, loc))
            with fits.open(SCR / name) as h:
                assert float(h[0].header['TEFF']) == temp
                assert len(h[1].data) == 103000
                assert h[1].data['WAVELENGTH'][-1] > 4.e5
    save(pd.DataFrame(rows), 'grid_inputs.csv')


if __name__ == '__main__':
    run()
