"""Optional checks of spatial tiling and the closest-approach search."""
from pathlib import Path
import numpy as np
import pandas as pd
from geometry import SCR, unit, reference_vectors, lightcone, possible_pairs

def check_sky():
    from astropy_healpix import HEALPix
    from astropy.coordinates import SkyCoord
    import sectors
    selected=[]
    def record(cell,lo,hi,tag,**kwargs):
        selected.extend(range(lo>>53,hi>>53))
        return pd.DataFrame({'source_id':[lo]})
    old=sectors.fetch
    try:
        sectors.fetch=record
        sectors.assemble()
    finally:
        sectors.fetch=old
    assert len(set(selected))==len(selected)
    omitted=np.setdiff1d(np.arange(768),selected)
    sub=(omitted[:,None]<<10)+np.arange(1024)
    h=HEALPix(nside=256,order='nested')
    lon,lat=h.healpix_to_lonlat(sub.ravel())
    mx=float(np.max(abs(SkyCoord(lon,lat).galactic.b.deg)))
    print('Omitted NSIDE 8 tiles, largest |b| of NSIDE 256 subcentres',len(omitted),mx)
    assert mx<14.

def check_pairs():
    d=pd.read_parquet(SCR/'stars.parquet').iloc[:3500]
    a=possible_pairs(d)
    x,v=reference_vectors(d)
    actual=set(zip(a.i,a.j))
    check=set()
    directions=unit(d.ra,d.dec)[0]
    for k in range(0,len(d),100):
        i,j=np.where(np.ones((min(100,len(d)-k),len(d)),dtype=bool))
        i+=k
        mask=j>i
        i,j=i[mask],j[mask]
        r,u=lightcone(x[i],x[j],v[i],v[j])
        speed=np.linalg.norm(u,axis=1)
        t=-np.sum(r*u,axis=1)/(speed**2*.001022712165)
        miss=np.linalg.norm(np.cross(r,u),axis=1)/speed
        phi=np.rad2deg(np.arccos(np.clip(np.sum(directions[i]*directions[j],axis=1),-1,1)))
        q=(abs(t)>=15)&(abs(t)<=150)&(speed>=15)&(speed<=120)&(miss>=.35)&(miss<=1.5)&(phi>=.1)
        check.update(zip(i[q],j[q]))
    print('Valid pairs, brute-force difference',len(check),len(actual^check))
    assert not actual^check

if __name__=='__main__':
    check_sky()
    check_pairs()
