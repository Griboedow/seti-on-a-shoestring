"""Condense PSF tables to target, fixed comparison and field ensemble."""
from astropy.coordinates import SkyCoord
from catalogs import ROOT,POS,np,pd,batches,parts,fits


def read(e):
    with fits.open(parts(e,"psfcat")[0]) as f:
        zp = f[0].header["MAGZP"]
        d = f[1].data
        z = pd.DataFrame({key:d[key].astype(float) for key in
                          ["sourceid","ra","dec","mag","sigmag","chi","flags"]})
    z["mag"] += zp
    return z,SkyCoord(z.ra,z.dec,unit="deg")


def valid(z):
    return (z.flags_value==0)&(z.chi<=4)&(z.sigmag>0)&(z.sigmag<.1)&np.isfinite(z.mag)


def sample(event,others):
    z,pos = read(event)
    z = z.rename(columns={"flags":"flags_value"})
    dist = pos.separation(SkyCoord(event.ra,event.dec,unit="deg")).arcsec
    target=z.iloc[np.argmin(dist)]
    assert np.min(dist)<1.5
    ok = valid(z)&(dist>=20)&(dist<=600)&(abs(z.mag-target.mag)<=1)
    stars=z.loc[ok].assign(radius=dist[ok]).nsmallest(20,"radius")
    rows=[]
    for j,e in enumerate([event,*others]):
        table,sky = read(e)
        # Negative one labels the faint fixed field object. Zero labels LHS 1817.
        locations=np.vstack([POS["control"],[e.ra,e.dec],stars[["ra","dec"]].values])
        coords=SkyCoord(locations[:,0],locations[:,1],unit="deg")
        ids,sep,_ = coords.match_to_catalog_sky(sky)
        near=table.iloc[ids].copy().rename(columns={"flags":"flags_value"})
        near["sep"]=sep.arcsec
        near["star"]=np.arange(-1,len(stars)+1)
        near["filefracday"]=e.filefracday
        near["event"]=event.filefracday
        near=near[near.sep<=1.5]
        assert near.sourceid.is_unique
        rows.append(near)
    return pd.concat(rows)


if __name__=="__main__":
    d=pd.concat([sample(e,others) for e,others in batches()])
    d[["sourceid","flags_value"]]=d[["sourceid","flags_value"]].astype(int)
    d.to_csv(ROOT/"sample.csv",index=False,float_format="%.8f")
