"""Subtract the known orbit on the detector and vary TESS reductions."""
import numpy as np
import pandas as pd
from astropy.io import fits
from astropy.wcs import WCS

from measure import HERE,PROJECT,load,path,metrics,extended,solve


def orbit(clock):
    # Rotate the four Gaia design columns from the published to the updated phase.
    gaia=pd.read_csv(PROJECT/"wobble/binary_visits.csv")
    ephem=(gaia.bjd-clock.epoch)/clock.period
    phase=2*np.pi*(ephem-gaia.phase).values[:,None]
    sky=gaia[["e","n","mu_e","mu_n","plx"]].values
    s=gaia[["se","sn"]].values
    c=gaia[["ce","cn"]].values
    x=np.column_stack((sky,s*np.cos(phase)+c*np.sin(phase),c*np.cos(phase)-s*np.sin(phase)))
    old=np.linalg.lstsq(np.column_stack((sky,s,c)),gaia.al,rcond=None)[0]
    ref=pd.read_csv(PROJECT/"wobble/free.csv").iloc[0]
    np.testing.assert_allclose(old[-4:],ref[["se","sn","ce","cn"]].values.astype(float),atol=1e-8)
    fit=np.linalg.lstsq(x,gaia.al,rcond=None)[0]
    orbit=fit[-4:].reshape(2,2)[::-1]
    model=pd.read_csv(PROJECT/"photocentre/fits.csv").iloc[0]
    tide=pd.read_csv(PROJECT/"tides/passbands.csv").query('band=="TESS"').iloc[1]
    shrink=lambda f: 1-f*(model.mass+.27)/model.mass
    scale=shrink(tide.wd_frac)/shrink(model.beta)
    print("C then S, east north in mas",orbit,"scale",scale)
    return orbit*scale


def background(sec,t):
    with fits.open(path(sec)) as a:
        d=a[1].data
        time=d["TIME"].astype(float)+a[1].header["BJDREFI"]+a[1].header.get("BJDREFF",0.)
        ok=np.isfinite(time)
        idx=np.searchsorted(time[ok],t)
        np.testing.assert_allclose(time[ok][idx],t,atol=1e-7,rtol=0)
        vals=d["SAP_BKG"][ok][idx].astype(float)
    assert np.isfinite(vals).all()
    return np.column_stack((vals,np.gradient(vals,t)/1000))


def run():
    clock=pd.read_csv(PROJECT/"epoch/fits.csv").query('mode=="joint" and band=="rv" and not elliptic').iloc[0]
    projected=orbit(clock)
    flares=HERE.parent/"flares"
    moments=pd.concat([pd.read_csv(flares/(p+"axes.csv")) for p in ("","later_")])
    events=pd.concat([pd.read_csv(flares/(p+"events.csv")) for p in ("","later_")])
    rows,tests=[],[]
    for sector in (19,20,59,60,73):
        t,data,center,_=load(sector)
        starts=events[events.sector==sector].time.values
        crowd=fits.getheader(path(sector),1)["CROWDSAP"]
        beam=crowd*.003106
        J=WCS(fits.getheader(path(sector),2),naxis=2).celestial.pixel_scale_matrix*3.6e6
        shift=projected@np.linalg.inv(J).T*crowd
        ref=moments.query('sector==@sector and signal=="pooled"').iloc[0]
        axis=np.array([ref.axis_col,ref.axis_row])
        flare=axis@[ref.col,ref.row]
        bg=background(sector,t)
        for tag,opts in [("default",{}),("one",dict(days=1.)),("four",dict(days=4.)),
                         ("trim",dict(clip=.005,window=60)),("background",dict(bg=bg)),
                         ("one_color",dict(reference=True))]:
            blocks=extended(t,data,center,clock,starts,True,2,**opts)
            b=solve(blocks.sum(axis=0))
            h,d=metrics(b,axis,beam)
            omit=solve(blocks.sum(axis=0)-blocks)
            ho,do=metrics(omit,axis,beam)
            tests.append(dict(sector=sector,case=tag,blocks=len(blocks),H=h,q_minus_p=d,
                              min_H=ho.min(),max_H=ho.max(),min_shift=do.min(),max_shift=do.max()))
            if tag!="default":
                continue
            corrected=b.copy()
            corrected[:2,1:]-=shift
            for name,v in [("along",axis),("across",np.array([-axis[1],axis[0]]))]:
                h0,d0=metrics(b,v,beam)
                h1,d1=metrics(corrected,v,beam)
                amp=np.linalg.norm(b[:2,0])
                # The largest displacement in any direction cannot exceed the semimajor axis.
                hmax=.5*crowd/(np.min(np.linalg.svd(J,compute_uv=False))*amp)
                p=(corrected[0,1:]/b[0,0]-b[2,1:]/b[2,0])@v
                rows.append(dict(sector=sector,channel=name,H=h0,H_after=h1,orbit_H=h0-h1,
                              bound=hmax,double_bound=2*hmax,q_minus_p=d0,corrected=d1,
                              p_relative=p/flare,q_relative=(p+d1)/flare))
    table=pd.DataFrame(rows)
    print(table.to_string(index=False))
    table.to_csv("astrometry.csv",index=False,float_format="%.9g")
    trials=pd.DataFrame(tests)
    print(trials.pivot(index="sector",columns="case",values="q_minus_p"))
    assert trials.query('case=="one_color"').H.abs().max()<1e-9
    trials.to_csv("controls.csv",index=False,float_format="%.9g")


if __name__=="__main__":
    run()
