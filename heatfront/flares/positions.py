"""Centroid of excess light via the SAP aperture first moments, in CCD pixels."""
import numpy as np
import pandas as pd
from astropy.io import fits
from scipy.special import ndtr

from extract import CACHE, PROJECT, RADIO, SECONDS


def path(sector):
    if sector==73:
        return CACHE/"s73.fits"
    rows = pd.read_csv(PROJECT/"phase/archive.csv")
    name = rows[rows.name.str.contains(f"-s{sector:04d}-") &
                rows.name.str.endswith("-s_lc.fits")].name.iloc[0]
    return RADIO/name if (RADIO/name).exists() else CACHE/name


def load(sector):
    with fits.open(path(sector)) as f:
        d = f[1].data
        time = d["TIME"].astype(float) + f[1].header["BJDREFI"]+f[1].header.get("BJDREFF",0.)
        x = np.column_stack([d[k].astype(float) for k in ("SAP_FLUX","MOM_CENTR1","MOM_CENTR2",
                                                          "POS_CORR1","POS_CORR2")])
        use = (d["QUALITY"]==0)&np.isfinite(time)&np.all(np.isfinite(x),axis=1)
        h = f[2].header
        origin = np.array([h["CRPIX1"]-1,h["CRPIX2"]-1])
        center = origin + np.array([h["CRVAL1P"],h["CRVAL2P"]])
        offsets = np.column_stack(np.where(f[2].data&2))[:,::-1]-origin
    return time[use],x[use],center,offsets


def fit(time,data,center,start,corrected=True,pre=False,add=None,full=False):
    idx = np.abs(time-start)<60/1440
    dt = (time[idx]-start)*1440
    a = data[idx]
    fl = a[:,0]
    pos = a[:,1:3]-center - corrected*a[:,3:5]
    y = np.column_stack((fl,fl[:,None]*pos))
    base = (dt<-5) | ((dt>30)&(not pre))
    use = (dt>-.1)&(dt<9.5)
    cadence = int(round(86400*np.median(np.diff(time[:100]))))
    if base.sum()<1800//cadence or use.sum()!=600//cadence:
        return None
    model = np.column_stack([np.ones(len(dt)),dt])
    expected = model @ np.linalg.lstsq(model[base],y[base],rcond=None)[0]
    extra = (y-expected)[use]
    if add is not None:
        signal,shift = add
        extra += (signal*expected[use,0])[:,None] * np.r_[1.,[shift,0.] if np.isscalar(shift) else shift][None,:]
    delta = extra[:,0]
    location = delta @ extra[:,1:] / (delta @ delta)
    result = (delta/expected[use,0], location)
    return result + (delta @ delta,) if full else result


def clipped(mask, sigma, shift):
    x = mask-shift
    area = np.prod(ndtr((x+.5)/sigma)-ndtr((x-.5)/sigma),axis=1)
    return area.sum(), np.average(mask,weights=area,axis=0)


def run():
    events = pd.read_csv("events.csv")
    rows,clips=[],[]
    for sector,df in events[events.main & (events.lower_rise>.05)].groupby("sector"):
        time,data,center,mask = load(sector)
        for width in (.5,.8):
            for theta in range(0,360,15):
                shift = 1.43*np.array([np.cos(np.deg2rad(theta)),np.sin(np.deg2rad(theta))])
                frac,offset = clipped(mask,width,shift)
                clips.append(dict(sector=sector,sigma=width,direction=theta,captured=frac,
                                  distance=np.linalg.norm(offset)))
            frac,offset = clipped(mask,width,np.zeros(2))
            clips.append(dict(sector=sector,sigma=width,direction=-1,captured=frac,distance=np.linalg.norm(offset)))
        for event in df.itertuples():
            signal,off = fit(time,data,center,event.time)
            _,raw = fit(time,data,center,event.time,False)
            _,pre = fit(time,data,center,event.time,pre=True)
            row = dict(sector=sector,start=event.time,phase=event.phase,peak=signal.max(),
                       col=off[0],row=off[1],distance=np.linalg.norm(off),
                       raw=np.linalg.norm(raw),pre=np.linalg.norm(pre))
            for shift,tag in [(0,"on"),(1,"away")]:
                dist=[]
                for candidate in time[::30]:
                    control = fit(time,data,center,candidate)
                    if control is None or np.max(np.abs(control[0]))>.02:
                        continue
                    _,estimate = fit(time,data,center,candidate,add=(signal,shift))
                    dist.append(np.linalg.norm(estimate))
                row[tag+"_p05"],row[tag+"_p95"] = np.quantile(dist,[.05,.95])
                row["trials"] = len(dist)
            rows.append(row)
    result = pd.DataFrame(rows)
    print(result.to_string(index=False))
    result.to_csv("positions.csv",index=False,float_format="%.13g")
    grouped = pd.DataFrame(clips)
    grouped["case"]=np.where(grouped.direction<0,"on","1.43 pixels")
    summary = grouped.groupby(["sector","case","sigma"]).agg(min_distance=("distance","min"),
                max_distance=("distance","max"),min_flux=("captured","min"),max_flux=("captured","max"))
    print(summary)
    summary.to_csv("aperture.csv",float_format="%.6g")


if __name__=="__main__":
    run()
