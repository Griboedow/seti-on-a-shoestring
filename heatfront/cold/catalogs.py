"""Planck PCCS2 plus PCCS2E catalog checks on the VLASS sample."""
import io
from pathlib import Path
import sys
import time

from astropy.coordinates import SkyCoord
import numpy as np
import pandas as pd
import requests

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"steady"))
from limit import get

CACHE = Path(__file__).resolve().parents[1]/"scratch"
API="https://vizier.cfa.harvard.edu/viz-bin/asu-tsv?"


def catalog(band):
    rows=[]
    for suffix in ("","e"):
        path=CACHE/f"p{band}{suffix}.tsv"
        if not path.exists():
            query=f"-source=J/A+A/594/A26/pccs{band}{suffix}&-out=Name,RAJ2000,DEJ2000,DetFlux{band}&-out.max=unlimited"
            r=requests.get(API+query,timeout=60)
            r.raise_for_status()
            assert r.content.count(b"\nPCCS2")>1000
            CACHE.mkdir(exist_ok=True)
            path.write_bytes(r.content)
            time.sleep(2)
        text=path.read_text().splitlines()
        selected=[line for line in text if line.startswith("PCCS2")]
        assert len(selected)>1000
        data=pd.read_csv(io.StringIO("\n".join(selected)),sep="\t",names=["source","ra","dec","mJy"])
        rows.append(data)
    return pd.concat(rows,ignore_index=True)


def centers():
    stars=pd.read_csv("stars.csv",dtype={"gaia":str})
    coords=pd.read_csv("forecast.csv")
    survey={}
    with get("stars.dat").open() as f:
        for line in f:
            if line[50:69].strip() not in ("J2016","J2016.0","J1991.25"):
                continue
            survey[line[210:238].strip().split(" ")[-1]]=line
    ra,dec,label=[],[],[]
    for idx,star in stars.iterrows():
        if star.gaia in survey:
            r=survey[star.gaia]
            d=float(r[96:115])
            dt=float(r[51:69])-2011
            dx=float(r[139:148].strip() or 0.)/np.cos(np.deg2rad(d))
            ra.append(float(r[70:88])-dx*dt/3.6e6)
            dec.append(d-float(r[157:166].strip() or 0.)*dt/3.6e6)
            label.append(r[:10])
        else:
            ra.append(coords.ra_cell.iloc[idx])
            dec.append(coords.dec_cell.iloc[idx])
            label.append("Gaia cell")
    pos=SkyCoord(ra,dec,unit="deg")
    rough=SkyCoord(coords.ra_cell,coords.dec_cell,unit="deg")
    assert np.max(pos.separation(rough).arcmin)<1
    return pd.DataFrame(dict(name=stars.name,control=stars.control,source=label,ra=ra,dec=dec))


def run():
    coords=centers()
    pos=SkyCoord(coords.ra,coords.dec,unit="deg")
    print("known positions",sum(coords.source!="Gaia cell"))
    field=[]
    tables=[]
    for b in (545,353):
        data=catalog(b)
        sky=SkyCoord(data.ra,data.dec,unit="deg")
        tables.append((data,sky))
        for name,obj in zip(coords.name,pos):
            sep=obj.separation(sky).arcmin
            idx=np.argmin(sep)
            n=((sep>=30)&(sep<=90)).sum()
            field.append(dict(name=name,GHz=b,nearest=data.source.iloc[idx],arcmin=sep[idx],
                              mJy=data.mJy.iloc[idx],matches=(sep<=5).sum(),local=n,
                              expected=n*5**2/(90**2-30**2)))
        print(b,len(data))
    result=pd.DataFrame(field)
    print(result[result.matches>0].to_string(index=False))
    print(result.groupby("GHz")[["matches","expected"]].sum())
    result.to_csv("crossmatch.csv",index=False,float_format="%.8g")
    # Positive map controls are cataloged in both bands at high Galactic latitude.
    (a,c),(b,d)=tables
    ids,sep,_=c.match_to_catalog_sky(d)
    use=(abs(c.galactic.b.deg)>35)&(sep.arcmin<1)&(a.mJy.values>2000)&(b.mJy.values[ids]>2000)
    select=np.flatnonzero(use)
    assert len(select)>=5
    sel=select[np.linspace(0,len(select)-1,5,dtype=int)]
    cal=pd.DataFrame(dict(name=a.source.values[sel],control=2,source="PCCS2",ra=a.ra.values[sel],
                          dec=a.dec.values[sel],Jy545=a.mJy.values[sel]/1e3,Jy353=b.mJy.values[ids[sel]]/1e3))
    print("calibrators",len(select),list(cal.name))
    pd.concat([coords,cal],ignore_index=True).to_csv("centers.csv",index=False,float_format="%.11g")


if __name__=="__main__":
    run()
