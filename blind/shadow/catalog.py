"""Re-query the exposure lists and check the astrometric input."""
from io import BytesIO
import requests
import pandas as pd
import numpy as np
from geometry import RA,DEC,PM,PAR
from fetch import files,HERE

HST = 'https://hst.esac.esa.int/tap-server/tap/sync'
GAIA = 'https://gea.esac.esa.int/tap-server/tap/sync'
STIS = """SELECT observationid, proposal_id, target_name, instrument_keywords
FROM caom2.observation WHERE proposal_id in ('14714','15221','15501')"""
STAR = ("SELECT source_id,ra,dec,pmra,pmdec,parallax,ruwe,phot_g_mean_mag "
        "FROM gaiadr3.gaia_source WHERE 1=CONTAINS(POINT('ICRS',ra,dec),"
        "CIRCLE('ICRS',184.778,16.548,0.02)) and phot_g_mean_mag<12")


def query(url,adql):
    r = requests.get(url,params=dict(REQUEST='doQuery',LANG='ADQL',FORMAT='csv',QUERY=adql),timeout=65)
    r.raise_for_status()
    return pd.read_csv(BytesIO(r.content))


if __name__ == '__main__':
    d = query(HST,STIS)
    obs = d[d.instrument_keywords.str.contains('OBSMODE=ACCUM')]
    ids = {x[:9] for x in files()}
    assert set(obs[obs.target_name=='HD-107146'].observationid)=={x for x in ids if x[5]!='3'}
    long = obs[obs.instrument_keywords.str.contains('EXPTIME=1652.0',regex=False)]
    assert set(long.observationid)=={x for x in ids if x[5]=='3'}
    try:
        stars = query(GAIA,STAR)
    except requests.RequestException as exc:
        print(f'Gaia TAP unavailable ({type(exc).__name__}). Checking archived Gaia DR3 row.')
        stars = pd.read_csv(HERE/'gaia.csv')
    g = stars[stars.source_id==3946438125929224320].iloc[0]
    assert g.ruwe<1.4
    np.testing.assert_allclose([g.ra,g.dec,g.pmra,g.pmdec,g.parallax],[RA,DEC,*PM*1000,PAR*1000],atol=1.e-8,rtol=0.)
    print('30 long HST observations and Gaia astrometry confirmed.')
