"""Audit C3 timing at the published K2 windows without reading any image values.

Rebuild the SOHO state and instrument clock file with --refresh. Epochs are TDB
for JPL Horizons and UTC for LASCO MID_DATE + MID_TIME/86400. --headers
compares the latter against start times and nominal exposure lengths.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import requests
from astropy.coordinates import get_body_barycentric
from astropy.time import Time, TimeDelta
from astropy.utils import iers
from astropy.constants import c
from scipy.interpolate import CubicHermiteSpline

iers.conf.auto_download=False
HERE=Path(__file__).resolve().parent
API="https://ssd.jpl.nasa.gov/api/horizons.api"
DIFF="https://soho.nascom.nasa.gov/solarsoft/soho/lasco/idl/data/calib/TIME_DIFF.DAT"
# https://soho.nascom.nasa.gov/solarsoft/packages/nrl/idl/nrlgen/lascoeit/time_correction2.pro
# https://soho.nascom.nasa.gov/solarsoft/packages/nrl/idl/nrlgen/lascoeit/adjust_all_date_obs.pro
QUERY=dict(COMMAND="-21",OBJ_DATA="YES",EPHEM_TYPE="VECTORS",CENTER="@0",
           START_TIME="2017-11-13 17:00",STOP_TIME="2017-11-16 17:00",
           STEP_SIZE="1 h",REF_PLANE="FRAME",REF_SYSTEM="ICRF",
           VEC_TABLE="2",VEC_CORR="NONE",OUT_UNITS="KM-S",CSV_FORMAT="YES")
C=c.to_value("km/s")
RA,DEC=np.deg2rad([234.275578,-19.142935])
N=np.array([np.cos(RA)*np.cos(DEC),np.sin(RA)*np.cos(DEC),np.sin(DEC)])


def trajectory():
    file=HERE/"soho.csv"
    if "--refresh" in sys.argv or not file.exists():
        r=requests.get(API,params=dict(format="json",**{k:f"'{v}'" for k,v in QUERY.items()}),timeout=45)
        r.raise_for_status()
        t=r.json()["result"]
        assert "SOHO" in t and "soho_2017" in t and "ICRF" in t and "(-21)" in t
        rows=[s.split(",") for s in t.split("$$SOE")[1].split("$$EOE")[0].strip().splitlines()]
        v=np.array([[z[0],*z[2:8]] for z in rows],dtype=float)
        assert v.shape==(73,7)
        state=pd.DataFrame(v,columns=["jd_tdb","x_km","y_km","z_km","vx_kms","vy_kms","vz_kms"])
        # Records for 2017 are two little-endian pairs of MJD and milliseconds.
        r=requests.get(DIFF,timeout=60)
        r.raise_for_status()
        tab=np.frombuffer(r.content,dtype="<i4").reshape(-1,4)
        assert tab[0,0]==len(tab)-1
        tab=tab[(tab[:,0]>=58069)&(tab[:,0]<=58074)]
        t=pd.DataFrame(tab,columns=["obe_day","obe_ms","lobt_day","lobt_ms"])
        assert len(t)==268
        pd.concat([state,t],ignore_index=True).to_csv(file,index=False,float_format="%.17g")
    cache=pd.read_csv(file)
    v=cache[cache.jd_tdb.notna()].iloc[:,:7].to_numpy()
    clocks=cache[cache.obe_day.notna()].iloc[:,7:].to_numpy(dtype="int64")
    sec=(v[:,0]-v[0,0])*86400
    np.testing.assert_allclose(sec,np.arange(73)*3600,atol=.0002,rtol=0.)
    # Interpolate odd hours from only the even ones to check the sampling.
    sparse=CubicHermiteSpline(sec[::2],v[::2,1:4],v[::2,4:],extrapolate=False)
    diff=np.linalg.norm(sparse(sec[1::2])-v[1::2,1:4],axis=1)
    print("Largest withheld vector error in km",max(diff))
    assert max(diff)<5
    return v[0,0],CubicHermiteSpline(sec,v[:,1:4],v[:,4:],extrapolate=False),clocks


def correction(d,clocks):
    # Level 0.5 only. Use latest preceding LOBT reference at start.
    day,ms,ref_day,ref_ms=clocks.T
    when=ref_day+ref_ms/86400000
    delta=(day-ref_day)*86400+(ms-ref_ms)/1000
    assert np.all(np.diff(when)>0)
    start=(d.mjd-d.seconds/172800).to_numpy()
    k=np.searchsorted(when,start,side="right")-1
    assert min(k)>0 and max(k)<len(delta)-1
    assert np.min(np.abs(when[:,None]-start))*86400>.06
    offsets=delta[k]
    assert min(offsets)>=-15 and max(offsets)<=500
    spread=delta[k[:,None]+[-1,0,1]].std(axis=1,ddof=1)
    print("LASCO clock ahead of LOBT, s",min(offsets),max(offsets))
    print("Largest local three-record scatter, s",max(spread))
    print("Largest interval since preceding clock sample, h",24*max(start-when[k]))
    return offsets,delta[k-1],delta[k+1]


def headers(d,t):
    from astropy.io.fits import getheader
    h=[getheader(HERE/"scratch"/n) for n in d.name]
    start=Time([v["DATE-OBS"].replace("/","-")+"T"+v["TIME-OBS"] for v in h],scale="utc")
    delta=(t-start).sec-d.seconds.to_numpy()/2
    obt=np.array([v["OBT_TIME"] for v in h])
    tai=(start.tai-Time("1958-01-01",scale="tai")).sec
    print("Midpoint minus (start + half duration), s",min(delta),max(delta))
    print("OBT minus TAI seconds since 1958, s",min(obt-tai),max(obt-tai))
    assert max(abs(delta))<.06 and max(abs(obt-tai))<.006


def inspect(d,bkjd,label,detail=False):
    events=pd.read_csv(HERE.parents[1]/"smear/events.csv").query("25<=event<=27")
    tag=np.zeros(len(d),int)
    for r in events.itertuples():
        offset=(bkjd-r.bkjd)*86400
        half=1800*r.duration_hours
        distance=abs(offset)-half
        tag[distance<=0]=r.event
        counts=[int(sum(d.valid&(distance<=pad))) for pad in [-120,0,120]]
        print(label,r.event,"valid contracted / nominal / expanded",counts,"all",sum(distance<=0))
        if detail:
            for name,bound in [("start",-half),("end",half)]:
                dt=offset-bound
                ix=np.argsort(np.where(d.valid,abs(dt),np.inf))[:2]
                print(name,[(d.name.iloc[k],round(float(dt[k]),3)) for k in ix])
            print("Near edge",list(d.name[abs(distance)<=120]))
            print("Straddling",list(d.name[abs(distance)<=d.seconds/2]))
    return tag


def main():
    d=pd.read_csv(HERE/"frames.csv").merge(pd.read_csv(HERE/"astrometry.csv",
             usecols=["name","valid"]),on="name",validate="one_to_one")
    assert len(d)==149 and d.valid.sum()==148
    t=Time(d.mjd.to_numpy(),format="mjd",scale="utc")
    if "--headers" in sys.argv:
        headers(d,t)
    epoch,model,clocks=trajectory()
    p=model((t.tdb-Time(epoch,format="jd",scale="tdb")).sec)
    earth=get_body_barycentric("earth",t).xyz.to_value("km").T
    assert np.isfinite(p).all()
    base=(t.tdb-Time(2454833.,format="jd",scale="tdb")).jd
    dt=(p-earth)@N/C
    print("SOHO minus Earth light time, s",min(dt),max(dt))
    angle=np.deg2rad(3.3/3600)
    radial=p@N
    perp=np.linalg.norm(p-radial[:,None]*N,axis=1)
    bound=(perp*np.sin(angle)+abs(radial)*(1-np.cos(angle)))/C
    print("3.3 arcsec change in SOHO light time, upper bound in ms",1000*max(bound))
    geo=inspect(d,base+earth@N/C/86400,"Earth")
    sc=inspect(d,base+p@N/C/86400,"SOHO",True)
    offsets,prev,nxt=correction(d,clocks)
    u=t-TimeDelta(offsets,format="sec")
    corrected=model((u.tdb-Time(epoch,format="jd",scale="tdb")).sec)
    base2=(u.tdb-Time(2454833.,format="jd",scale="tdb")).jd
    bkjd=base2+corrected@N/C/86400
    final=inspect(d,bkjd,"SOHO corrected",True)
    np.testing.assert_array_equal(geo,sc)
    np.testing.assert_array_equal(geo,final)
    assert [sum((final==n)&d.valid) for n in (25,26,27)]==[3,29,6]
    for other in (prev,nxt):
        # Check sensitivity to the adjacent record. This is not a timing guarantee.
        changed=t-TimeDelta(other,format="sec")
        position=model((changed.tdb-Time(epoch,format="jd",scale="tdb")).sec)
        value=(changed.tdb-Time(2454833.,format="jd",scale="tdb")).jd+position@N/C/86400
        tag=inspect(d,value,"Adjacent clock sample")
        np.testing.assert_array_equal(tag,final)
    print("All nominal dip assignments agree.")


if __name__=="__main__":
    main()
