"""Transverse distance between the two observing sites at each passing wavefront."""
from predict import ROOT,verify,save,pd,np,sys
from space import CACHE
from geometry import PALOMAR
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
from astropy.constants import au,c
from astropy.io import fits
import astropy.units as u
sys.path.insert(0,str(ROOT.parent/'footprints'))
from timecheck import observer,orbit,sky,dot

def run():
    verify()
    p=pd.read_csv(ROOT/'predictions.csv')
    x=pd.read_csv(ROOT/'tess.csv').set_index('node')
    b=p.btjd.to_numpy()
    n=sky(p.RA.to_numpy(),p.Dec.to_numpy())
    path=orbit()
    at_tess=observer(path,b,n)
    t=Time(p.obsjd.to_numpy(),15./86400.,scale='utc',format='jd',location=PALOMAR)
    at_site=t.tdb.jd1-2457000.+t.tdb.jd2
    earth=get_body_barycentric('earth',t).xyz.to_value(u.au).T
    site=earth+PALOMAR.get_gcrs_posvel(t)[0].xyz.to_value(u.au).T
    delta=(path(at_tess)-site)*au.to_value(u.km)
    line=dot(delta,n)
    distance=np.linalg.norm(np.cross(delta,n),axis=1)
    delay=86400.*(at_tess-at_site)
    assert np.max(abs(delay+line/c.to_value(u.km/u.s)))<1.e-3
    assert np.all((distance>0.)&(distance<500000.))
    check=[]
    for j in p.node:
        r=x.loc[j]
        with fits.open(CACHE/r.file,memmap=False) as hd:
            d=hd[1].data
            m=np.isin(d['CADENCENO'],[r.cad1,r.cad2])
            assert m.sum()==2
            y=d['TIME'][m].astype(float)
            z=d['TIMECORR'][m].astype(float)
            w=observer(path,y,sky(r.ra,r.dec))
            check.append(np.max(abs(y-w-z))*86400.)
    out=pd.DataFrame(dict(node=p.node,TIC=p.TIC,projected_km=distance,
             physical_km=np.linalg.norm(delta,axis=1),tess_minus_site_s=delay,
             max_clock_residual_s=check))
    print(out.describe().round(4).to_string())
    assert max(check)<2.
    save(out,'separation.csv')

if __name__=='__main__': run()
