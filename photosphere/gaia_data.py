"""Gaia DR4 catalogue cross-checks and DR3 sampled low-resolution spectra."""
from sample import A, B, SCR, REPO, old, standards, save, np, pd, sys
from atlas_data import fetch, VIZ
import requests
import time
import hashlib

GAIA = 'https://gea.esac.esa.int/'
TAP = GAIA + 'tap-server/tap/sync'
DL = GAIA + 'data-server/data'
WIDE = '319.1130059,-28.498878,0.015'
NAMES = [A, *standards().id, *old()]
ALL = '(' + ','.join(NAMES) + ')'
TWO = '(' + A + ',' + B + ')'


def tap(tag, query):
    row = fetch(tag, TAP, dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', QUERY=query), wait=3.)
    print(tag, 'data rows', len(pd.read_csv(SCR / tag)), flush=True)
    return row


def lists():
    rows = []
    rows.append(tap('dr4_src.csv', "SELECT * FROM gaiadr4.gaia_source WHERE 1=CONTAINS("
                    "POINT('ICRS',ra,dec),CIRCLE('ICRS'," + WIDE + '))'))
    rows.append(tap('gaia_tabs', 'SELECT source_id,has_xp_sampled,has_xp_continuous,teff_gspphot,mh_gspphot'
                    ' FROM gaiadr3.gaia_source WHERE source_id IN ' + ALL))
    rows.append(tap('gaia_a.csv', 'SELECT * FROM gaiadr3.astrophysical_parameters WHERE source_id='+A))
    for tab in ['nss_two_body_orbit', 'nss_masses', 'nss_multiplicity', 'ap_rvs', 'vari_rotation_modulation',
                'vari_flaring_star', 'gaia_source', 'ap_xp']:
        q = ('SELECT * FROM gaiadr4.' + tab + ' WHERE source_id IN ' + ALL)
        try:
            rows.append(tap('dr4_' + tab + '.csv', q))
        except Exception as e:
            print(tab, type(e).__name__, flush=True)
    rows.append(tap('var2.csv', 'SELECT source_id,iqr_mag_rp,iqr_mag_g_fov,mad_mag_rp,mad_mag_g_fov '
                    'FROM gaiadr4.vari_summary WHERE source_id IN ' + TWO))
    save(pd.DataFrame(rows), 'gaia_inputs.csv')


def spectra():
    avail = pd.read_csv(SCR / 'gaia_tabs', dtype={'source_id': str}).set_index('source_id')
    names = [name for name in NAMES if avail.loc[name, 'has_xp_sampled']]
    records = []
    # Small requests avoid the large-file path. Only published stellar spectra are used.
    for i in [*range(0,min(24,len(names)),6), *range(24,len(names),2)]:
        ids = names[i:i+(6 if i<24 else 2)]
        params = dict(RETRIEVAL_TYPE='XP_SAMPLED', ID=','.join(ids), FORMAT='CSV',
                      DATA_STRUCTURE='DATAMODEL_GAIA', RELEASE='Gaia DR3')
        p = SCR / f'xp_{i:02}.csv'
        if not p.exists():
            for attempt in range(3):
                try:
                    r = requests.get(DL, params=params, timeout=(15, 320))
                    r.raise_for_status()
                    assert r.content.startswith(b'source_id,')
                    p.write_bytes(r.content)
                    print(p.name, len(r.content), flush=True)
                    time.sleep(8.)
                    break
                except Exception:
                    if attempt == 2:
                        raise
                    time.sleep(90.)
        check = pd.read_csv(p, dtype={'source_id': str})
        assert sorted(check.source_id) == sorted(ids)
        records.append(dict(name=p.name, url=requests.Request('GET', DL, params=params).prepare().url,
                           size=p.stat().st_size, sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
    save(pd.DataFrame(records), 'xp_inputs.csv')


if __name__ == '__main__':
    if '--xp' in sys.argv:
        spectra()
    else:
        lists()
