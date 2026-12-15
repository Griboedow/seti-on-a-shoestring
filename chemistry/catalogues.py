"""Identify independent spectroscopy of the 85 targets without reading D6 data."""
from pathlib import Path
import sys,hashlib,io
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy import units as u

ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
SCR.mkdir(exist_ok=True)
ABS = ROOT.parent/'absorption'
sys.path.insert(0,str(ABS))
import mearth
mearth.SCR = SCR
TARGET = '1005873614080407296'
IRSA = 'https://irsa.ipac.caltech.edu/TAP/sync'


def sources():
    v = pd.read_csv(ROOT.parent/'edge'/'targets.csv',dtype={'id':str})
    old = pd.read_csv(ROOT.parent/'colour'/'targets.csv',dtype={'id':str})
    assert len(v)==v.id.nunique()==85 and set(v.id).isdisjoint(old.id)
    return pd.concat([old[old.id==TARGET],v],ignore_index=True)


def at_epoch(v,dt):
    a = v.RA_ICRS+dt*v.pmRA/3.6e6/np.cos(np.deg2rad(v.DE_ICRS))
    d = v.DE_ICRS+dt*v.pmDE/3.6e6
    return SkyCoord(a.to_numpy(),d.to_numpy(),unit=u.deg)


def cached(name):
    old = ABS/'scratch'/name
    dest = SCR/name
    if old.exists() and not dest.exists():
        dest.write_bytes(old.read_bytes())


def table(label):
    cached(label+'.tsv')
    return mearth.table({'newton':'J/AJ/147/20/table6','terrien':'J/ApJS/220/16/table4'}[label],label+'.tsv')


def twomass(ids):
    ids = sorted(set(ids))
    query = ('SELECT ra, dec, designation, j_m, k_m, jdate FROM fp_psc WHERE designation IN ('+
             ','.join("'"+name+"'" for name in ids)+')')
    url = requests.Request('GET',IRSA,params={'QUERY':query,'REQUEST':'doQuery','LANG':'ADQL','FORMAT':'csv'}).prepare().url
    path = SCR/'epochs.csv'
    if not path.exists():
        r = requests.get(url,timeout=(15,120))
        r.raise_for_status()
        assert r.content.startswith(b'ra,dec,designation') and len(r.content)<100_000
        path.write_bytes(r.content)
    raw = path.read_bytes()
    mearth.manifest.append(dict(url=url,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
    phot = pd.read_csv(io.BytesIO(raw)).set_index('designation')
    assert set(phot.index)==set(ids) and phot.index.is_unique
    return phot


def matches():
    v = sources()
    j2000 = at_epoch(v,-16.)
    result = v[['id','Ksmag']].copy()
    for label in ['newton','terrien']:
        p = table(label)
        newton = label=='newton'
        pos = SkyCoord(p.RAJ2000.to_numpy(),p.DEJ2000.to_numpy(),
                       unit=(u.hourangle if newton else u.deg,u.deg))
        idx,sep,_ = j2000.match_to_catalog_sky(pos)
        other_sep = j2000.match_to_catalog_sky(pos,nthneighbor=2)[1]
        assert min(other_sep.arcsec)>10.
        mapped = p.iloc[idx].reset_index(drop=True)
        if newton:
            mask = (sep.arcsec<=2.)&((v.Ksmag-pd.to_numeric(mapped.Kmag,errors='coerce')).abs()<.05)
            result['newton_sep_as'] = np.where(mask,sep.arcsec,np.nan)
            columns = ['Name','SpT','EWNa','EWCa','H2O-K2']
        else:
            # The 2MASS name stores coordinates at the survey epoch. This
            # differs from J2000 by enough to matter to the fastest stars.
            ix = np.flatnonzero(sep.arcsec<10.)
            phot = twomass(mapped.loc[ix,'2MASS']).loc[mapped.loc[ix,'2MASS']].reset_index(drop=True)
            t = Time(phot.jdate.to_numpy(),format='jd').jyear
            v0 = v.iloc[ix].reset_index(drop=True)
            actual = SkyCoord(phot.ra.to_numpy(),phot.dec.to_numpy(),unit=u.deg)
            residual = actual.separation(at_epoch(v0,t-2016.)).arcsec
            good = ((residual<1.)&(abs(v0.Ksmag-phot.k_m)<.05)&(abs(v0.Jmag-phot.j_m)<.05))
            mask = np.zeros(len(v),bool)
            mask[ix] = good
            result.loc[ix,'terrien_sep_at_2000_as'] = sep.arcsec[ix]
            result.loc[ix,'twomass_jd'] = phot.jdate.to_numpy()
            result.loc[ix,'terrien_sep_at_obs_as'] = residual
            columns = ['2MASS','NSpT','NFeH','MFeHK','NCO161','NCO162','RH2OK2']
        for col in columns:
            result[label+'_'+col] = mapped[col].where(mask)
        assert result[label+'_'+columns[0]].dropna().is_unique
    result.to_csv(ROOT/'matches.csv',index=False,float_format='%.11g')
    pd.DataFrame(mearth.manifest).to_csv(ROOT/'catalogue_sources.csv',index=False)
    return result


if __name__=='__main__':
    result = matches()
    print(result.dropna(subset=['terrien_2MASS'])[['id','terrien_2MASS','terrien_sep_at_2000_as','terrien_sep_at_obs_as']].round(4).to_string(index=False))
    print(pd.crosstab(result.newton_Name.notna(),result.terrien_2MASS.notna()))
