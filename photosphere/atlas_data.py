"""2MASS Atlas images and overlapping scans, plus an independent DENIS field."""
from sample import A, B, OPTICAL, REPO, SCR, gcns, old, standards, save, np, pd
from astropy.table import Table
from astropy.io import fits
import requests
import time
import hashlib
import io

IRSA = 'https://irsa.ipac.caltech.edu/'
POS = '319.112691,-28.498678'
VIZ = 'https://vizier.cfa.harvard.edu/viz-bin/asu-tsv'
TAP = IRSA + 'TAP/sync'
SESSION = requests.Session()
SESSION.headers['User-Agent'] = 'SETI-on-a-Shoestring/1.0 (2MASS archival stellar comparison)'


def fetch(path, url, params=None, wait=4.):
    dest = SCR / path
    link = requests.Request('GET', url, params=params).prepare().url
    if not dest.exists():
        for i in range(3):
            try:
                r = SESSION.get(url, params=params, timeout=(15, 120))
                r.raise_for_status()
                assert 40 < len(r.content) < 20_000_000 and not r.content.startswith(b'<')
                dest.with_suffix('.tmp').write_bytes(r.content)
                dest.with_suffix('.tmp').replace(dest)
                print(path, len(r.content), flush=True)
                time.sleep(wait)
                break
            except Exception:
                if i == 2:
                    raise
                time.sleep(120. * (i + 1))
    return dict(name=path, url=link, size=dest.stat().st_size,
                sha256=hashlib.sha256(dest.read_bytes()).hexdigest())


def tap(name, q):
    return fetch(name, TAP, dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=q))


def near(radius):
    return f"1=CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{POS},{radius}))"


def run():
    rows = [fetch('atlas.tbl', IRSA + 'ibe/search/twomass/allsky/allsky', dict(POS=POS))]
    tab = Table.read(SCR / 'atlas.tbl', format='ascii.ipac').to_pandas()
    for r in tab.sort_values(['scanno', 'filter']).itertuples():
        base = f'{int(r.ordate):06d}{r.hemisphere}/s{r.scanno:03d}/image/{r.fname}'
        rows.append(fetch(r.fname, IRSA + 'ibe/data/twomass/allsky/allsky/' + base))
        with fits.open(SCR / r.fname) as h:
            assert h[0].data.shape == (r.nl, r.ns)
    save(tab[['fname', 'scanno', 'ut_date', 'ut', 'coadd_key', 'filter', 'magzp', 'seesh']], 'images.csv')
    for tag in ['fp_psc', 'pt_src_rej']:
        q = 'SELECT TOP 30 * FROM ' + tag + ' WHERE ' + near('0.001')
        rows.append(tap(tag + '.csv', q))
    rows.append(tap('local.csv', 'SELECT * FROM fp_psc WHERE ' + near('0.26') + ' AND k_m<14'))
    ids = [A, *standards().id, *old()]
    d = gcns('stars', ['GaiaEDR3', '2MASS']).set_index('id').loc[ids]
    names = d['2MASS'].str.strip()
    assert names.str.fullmatch('[0-9]{8}[+-][0-9]{7}').all()
    cols = ('designation,ra,dec,j_m,h_m,k_m,j_msigcom,h_msigcom,k_msigcom,rd_flg,ph_qual,'
            'bl_flg,cc_flg,ndet,prox,scan,xdate,j_psfchi,h_psfchi,k_psfchi,j_m_stdap,h_m_stdap,k_m_stdap')
    q = 'SELECT ' + cols + " FROM fp_psc WHERE designation IN ('" + "','".join(names) + "')"
    rows.append(tap('standards.csv', q))
    # The independent survey may have multiple strips at the same position.
    params = {'-source': 'B/denis/denis', '-c': POS.replace(',', ' '), '-c.rm': '15.5',
              '-out.all': '', '-out.max': 'unlimited', 'Kmag': '<14'}
    rows.append(fetch('denis_field.tsv', VIZ, params))
    save(pd.DataFrame(rows), 'infrared_inputs.csv')


if __name__ == '__main__':
    run()
