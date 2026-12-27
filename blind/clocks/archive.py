"""Reconstruct the archived selection and acquire independent data."""
from pathlib import Path
import sys
import time

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / 'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0, str(ROOT.parent))
from download import download

TAP = "https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
QUERY = ("select kepid,kepoi_name,ra,dec,koi_kepmag,koi_period,koi_period_err1,"
         "koi_time0bk,koi_time0bk_err1,koi_duration,koi_depth,koi_disposition,"
         "koi_fpflag_nt,koi_fpflag_ss,koi_fpflag_co,koi_fpflag_ec,koi_comment "
         "from q1_q17_dr25_koi")
CURRENT = ("select kepid,kepoi_name,koi_disposition,koi_pdisposition,koi_comment,"
           "kepler_name from cumulative")


def read(name, query):
    p = SCR / name
    if not p.exists():
        r = requests.get(TAP, params=dict(query=query, format='csv'), timeout=120)
        r.raise_for_status()
        p.write_bytes(r.content)
    return pd.read_csv(p)


def cohort():
    d = read('koi.csv', QUERY)
    # Prior-work comparison only. The classification and selection do not use these rows.
    d[d.kepid.isin([9541094,9541163])].to_csv(ROOT / 'context.csv', index=False)
    current = read('cur.csv', CURRENT)
    flags = d.koi_comment.str.contains('MARSHALL|RUBBLE|SKYE', na=False)
    secondary = d.koi_fpflag_ss.eq(1) & (d.koi_period < 10) & (d.koi_depth > 10000)
    primary = flags & (d.koi_fpflag_nt == 1) & (
        d.koi_fpflag_ss + d.koi_fpflag_co + d.koi_fpflag_ec == 0)
    d['group'] = 'secondary'
    d.loc[flags, 'group'] = 'other flags'
    d.loc[primary, 'group'] = 'primary'
    d['ground'] = primary & d.koi_kepmag.between(11.8, 18, inclusive='neither') & (d.koi_depth > 2500)
    d['current'] = d.kepoi_name.map(current.set_index('kepoi_name').koi_disposition)
    return d[flags | secondary].sort_values('kepoi_name')


def gaia():
    dest = SCR / 'gaia.csv'
    if dest.exists():
        return
    query = (ROOT / 'gaia.adql').read_text()
    params = dict(REQUEST='doQuery', LANG='ADQL', FORMAT='csv', MAXREC=500000,
                  QUERY=query, PHASE='RUN')
    r = requests.post('https://gea.esac.esa.int/tap-server/tap/async',
                      data=params, allow_redirects=False, timeout=60)
    r.raise_for_status()
    url = r.headers['Location'].replace('http://', 'https://')
    print(url, flush=True)
    for _ in range(90):
        time.sleep(8)
        phase = requests.get(url+'/phase', timeout=60)
        phase.raise_for_status()
        if phase.text.strip() == 'COMPLETED':
            r = requests.get(url+'/results/result', timeout=120)
            r.raise_for_status()
            assert 0 < len(r.content.splitlines()) - 1 < 500000
            dest.write_bytes(r.content)
            return
        if phase.text.strip() in ('ERROR', 'ABORTED'):
            raise RuntimeError(requests.get(url+'/error', timeout=60).text[:800])
    raise TimeoutError(url)


if __name__ == '__main__':
    d = cohort()
    print(d.groupby('group').size(), d.ground.sum(), flush=True)
    d.to_csv(ROOT / 'kepler.csv', index=False)
    if 'gaia' in sys.argv:
        gaia()
    else:
        download('clocks', d[d.ground].rename(columns={'kepoi_name':'field'}), 58100, 61200)
