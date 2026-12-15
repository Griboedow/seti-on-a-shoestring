"""Identify visits to named stars in both halves of a radio telescope cadence."""
from pathlib import Path
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
NETWORK=ROOT.parent/'network'
GBT=EarthLocation.from_geodetic(-79.839835*u.deg,38.433121*u.deg,807.43*u.m)
C=299792458.

def schedule():
    a=pd.read_csv(NETWORK/'scans.csv')
    assert np.array_equal(a.start.to_numpy()[1:],a.stop.to_numpy()[:-1])
    assert a.stop.iloc[-1]==28858709 and a.start.iloc[0]==0
    valid=a.name.str.fullmatch(r'HIP\d+|GJ[0-9.]+[A-Z]*')
    m=a[valid].copy()
    centres=m.groupby('name')[['ra_deg','dec_deg']].transform('median')
    sky=SkyCoord(centres.ra_deg.to_numpy()*u.deg,centres.dec_deg.to_numpy()*u.deg)
    dirs=SkyCoord(a.ra_deg.to_numpy()*u.deg,a.dec_deg.to_numpy()*u.deg)
    m['separation']=sky.separation(dirs[m.index]).arcmin
    m['aim_ra']=sky.ra.deg
    m['aim_dec']=sky.dec.deg
    t=Time(m.mjd.to_numpy(),format='mjd',scale='utc')
    def velocity(offset):
        return sky.radial_velocity_correction(kind='barycentric',location=GBT,obstime=t+offset*u.s).to_value(u.m/u.s)
    m['v']=velocity(0.)
    m['acc']=(velocity(287.78)-m.v)/287.78
    m=m[m.separation<3].copy()
    pairs=[]
    for name,g in m.groupby('name'):
        if g.mjd.max()-g.mjd.min()<=1: continue
        for i,r in g.iterrows():
            rows=g[(g.mjd>r.mjd+1)&(abs(g.v-r.v)>1000)&(g.run!=r.run)]
            for j,s in rows.iterrows():
                pairs.append(dict(star=name,early=i,late=j,days=s.mjd-r.mjd,delta_v=s.v-r.v,
                                  first_role='primary' if r.on else 'reference',
                                  next_role='primary' if s.on else 'reference'))
    table=pd.DataFrame(pairs)
    m=m.loc[np.unique(table[['early','late']])].copy()
    refs=[]
    for i,r in m.iterrows():
        near=a[(a.run==r.run)&(abs(a.mjd-r.mjd)*86400<=1900)&(a.name!=r['name'])]
        sep=dirs[i].separation(dirs[near.index]).deg
        for j,ang in zip(near.index,sep):
            if ang>=1: refs.append((i,j,ang))
    ref=pd.DataFrame(refs,columns=['scan','other','degrees'])
    m['other_scans']=ref.groupby('scan').size().reindex(m.index).fillna(0).astype(int)
    ok=m[m.other_scans>=2].index
    table['covered']=table.early.isin(ok)&table.late.isin(ok)
    m.index.name='scan'
    return table,m,ref

if __name__=='__main__':
    table,m,ref=schedule()
    print('eligible',len(table),table.star.nunique(),len(m),'with controls',table.covered.sum(),table[table.covered].star.nunique())
    print(table.groupby(['first_role','next_role']).star.nunique())
    print('only references',len(set(table.star)-set(m[m.on].name)))
    table.to_csv(ROOT/'pairs.csv',index=False,float_format='%.12g')
    m[['name','mjd','run','status','start','stop','aim_ra','aim_dec','separation','v','acc','other_scans']].to_csv(ROOT/'visits.csv',float_format='%.15g')
    ref.to_csv(ROOT/'directions.csv',index=False,float_format='%.9g')
