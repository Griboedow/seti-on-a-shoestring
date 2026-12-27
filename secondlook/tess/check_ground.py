"""Brute-force phase groups and every offset of the ground recovery test."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
ROOT=Path(__file__).resolve().parent


def design(x,s):
    t=(x[None,:]-s[:,None])%1
    return (np.minimum(t,1-t)<=.012,abs(t-.5052363)<=.012,
            np.minimum(abs(t-.25),abs(t-.75))<=.04)


def verify(band):
    d=pd.read_csv(ROOT/'ztf.csv.gz').query('filtercode == @band')
    # Rebuild median residuals and use independently paired dates.
    d['res']=d.mag-d.groupby('oid').mag.transform('median')
    np.testing.assert_allclose(d.res,d.residual,atol=1.e-10)
    ab=d.pivot(index='expid',columns='site',values='res').dropna()
    a=d.query("site=='neighbor'").set_index('expid').loc[ab.index]
    pos=EarthLocation.from_geodetic(-116.863,33.357,1706.)
    t=Time(a.mjd.values+a.exptime.values/172800,format='mjd',scale='utc',location=pos)
    bjd=(t.tdb+t.light_travel_time(SkyCoord(8.76423120157,58.13966393775,unit='deg'))).tcb
    np.testing.assert_allclose(bjd.jd,2455197.5+a.tcb,rtol=0,atol=1.e-8)
    x=((a.tcb.values-2763.19752636118)*.15453412039107-.77442163)%1
    day=a.mjd.values.astype(int)
    real=pd.read_csv(ROOT/'positions.csv').query('band==@band')
    y=(ab.neighbor-ab.central).values
    expected=pd.read_csv(ROOT/'shifts.csv').query('band==@band')
    fake=pd.read_csv(ROOT/'recover.csv').query('band==@band')
    for off in range(8):
        mask=design(x,np.arange(2000)/2000+off/128)
        # One mean per UTC day. An explicit dense matrix has no sparse-bin indexing.
        weights=[]
        sizes=[]
        for w in mask:
            z=w.astype(float)
            count=np.zeros(2000,dtype=int)
            for k in np.unique(day):
                i=day==k
                n=w[:,i].sum(axis=1)
                count+=n>0
                z[:,i]/=np.maximum(n,1)[:,None]
            weights.append(z/np.maximum(count,1)[:,None])
            sizes.append(count)
        ok=(sizes[0]>=6)&(sizes[1]>=6)&(sizes[2]>=20)
        A,B=[q-weights[2] for q in weights[:2]]
        if off==0:
            s=np.minimum(A@y,B@y)
            np.testing.assert_allclose(s,expected.statistic,atol=1.e-10)
            assert np.array_equal(ok,expected.supported)
            for q,row in zip((A,B),real.itertuples()):
                np.testing.assert_allclose([q[0]@ab.central.values,q[0]@ab.neighbor.values],
                                           [row.central,row.neighbor],atol=1.e-10)
            print(band,len(a),sum(ok),sum(ok & (s>=s[0]-1.e-12)))
        for j in range(0,2000,125):
            gain=mask[0][j]|mask[1][j]
            v=y+.12*gain
            scores=np.minimum(A@v,B@v)
            f=fake.iloc[off+8*(j//125)]
            assert f.supported==ok[j] and ok.sum()>=500
            if ok[j]:
                rank=(scores[ok]>=scores[j]-1e-12).mean()
                np.testing.assert_allclose(rank,f['rank'],atol=1.e-10)
                worst=[]
                for w in mask[:2]:
                    daily=pd.Series(v[w[j]]).groupby(day[w[j]]).mean()
                    worst.append(daily.nsmallest(len(daily)-1).mean()-weights[2][j]@v)
                assert f.recovered==(rank<=.05 and min(worst)>=.03 and scores[j]>=.03)


if __name__=='__main__':
    for b in ['zr','zg']:
        verify(b)
