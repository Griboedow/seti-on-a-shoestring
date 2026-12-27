"""Independent ASAS-SN observations at the published transit times."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.time import Time
from astropy.constants import c
from astropy import units as u

ROOT = Path(__file__).resolve().parent
PROJECT = ROOT.parents[1]


def observations(name,ra,dec):
    d = pd.read_csv(ROOT/f"{name}_v.csv")
    d["mag"] = pd.to_numeric(d.mag,errors="coerce")
    valid = np.isfinite(d[["hjd","mag","mag_err","flux","flux_err"]]).all(axis=1)
    d["usable"] = valid & (d.mag_err>0) & (d.mag_err<90) & (d.flux_err>0) & (d.flux>0)
    # HJD(UTC) already includes the observer-to-Sun light time.
    t = Time(d.hjd.to_numpy(),format="jd",scale="utc").tdb
    n = SkyCoord(ra,dec,unit="deg").cartesian
    correction = (get_body_barycentric("sun",t).dot(n)/c).to_value(u.day)
    d["bjd"] = t.jd+correction
    return d


def hd():
    d = observations("hd",234.27559,-19.14292)
    events = pd.read_csv(PROJECT/"smear/events.csv")
    center = events.bkjd.to_numpy()+2454833
    half = events.duration_hours.to_numpy()/48
    gap = (np.abs(d.bjd.to_numpy()[:,None]-center)-half)*24
    near = gap.argmin(axis=0)
    rows = events.assign(hjd=d.hjd.to_numpy()[near],camera=d.camera.to_numpy()[near],
                         edge_hours=gap.min(axis=0),inside=(gap<=0).sum(axis=0))
    rows.to_csv(ROOT/"closest.csv",index=False,float_format="%.8f")
    assert rows.edge_hours.min()>200/3600
    season = d[d.bjd.between(2457993.5,2458078.5)].copy()
    print("Closest event",rows.loc[rows.edge_hours.idxmin()].to_dict())
    print("Epochs and usable",len(d),d.usable.sum(),"in search",len(season),season.usable.sum())
    print(season.to_string(index=False))
    good = d[(d.camera=="bg") & d.usable & d.bjd.between(2457993.5-30,2458078.5+30)]
    nights = good.groupby(good.hjd.astype(int)).flux.median()
    sigma = 1.4826*np.median(abs(nights/nights.median()-1))
    err = np.median(season.flux_err/season.flux)
    print("Night count, MAD ppm, typical formal ppm, V",len(nights),1e6*sigma,1e6*err,d.mag.median())
    print("Ideal one per dip S/N",np.linalg.norm(events.depth_ppm)/(err*1e6))
    print("ESO matches",len(pd.read_csv(ROOT/"eso.csv")))


if __name__=="__main__":
    hd()
