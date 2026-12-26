"""Actual beam recovery near the sampled sky patches."""
import io
import time

from astropy.coordinates import SkyCoord
import numpy as np
import pandas as pd
import requests

import catalogs
from mapdata import CACHE, download, region, target_positions, vectors
from forecast import TG, contrast
from mapfit import pixels, fits, patch


def more(band):
    rows=[]
    for suffix in ("","e"):
        path=catalogs.CACHE/f"ellipse{band}{suffix}.tsv"
        if not path.exists():
            cols=f"Name,RAJ2000,DEJ2000,DetFlux{band},AperFlux{band},PSFFlux{band},GauFWHMEff,GauSemi1,GauSemi2"
            query=f"-source=J/A+A/594/A26/pccs{band}{suffix}&-out={cols}&-out.max=unlimited"
            r=requests.get(catalogs.API+query,timeout=60)
            r.raise_for_status()
            assert r.content.count(b"\nPCCS2")>1000
            path.write_bytes(r.content)
            time.sleep(2)
        text=path.read_text().splitlines()
        selected=[line for line in text if line.startswith("PCCS2")]
        assert len(selected)>1000
        data=pd.read_csv(io.StringIO("\n".join(selected)),sep="\t",
                         names=["source","ra","dec","det","aper","psf","reported","ax1","ax2"],skipinitialspace=True)
        rows.append(data)
    return pd.concat(rows,ignore_index=True)


def run():
    cfg,centers=target_positions()
    loc=SkyCoord(cfg.ra,cfg.dec,unit="deg")
    sky,maps=pixels()
    field=pd.read_csv("map_fits.csv").query("control==2")
    trials=np.zeros((1,2))
    result=[]
    for k,b in enumerate((545,353)):
        data=more(b)
        src=SkyCoord(data.ra,data.dec,unit="deg")
        rank,dist,_=src.match_to_catalog_sky(loc)
        data["width"]=np.sqrt(data.ax1*data.ax2)
        good=(abs(src.galactic.b.deg)>25)&(data.det>1e3)
        good&=(abs(data.psf/data.det-1)<=.25)&data.source.str.startswith("PCCS2 ")
        assert not np.any(good&(dist.arcmin<=75)&(data.reported.between(4.,6.)))
        good&=data.width.between(4.,6.)
        nearby=good&(dist.arcmin<=75)
        far=data[good&~nearby].sort_values("source").index.values
        chosen=far[np.linspace(0,len(far)-1,min(len(far),15),dtype=int)]
        print(b,"near",nearby.sum(),"all",good.sum(),"added",len(chosen),flush=True)
        if len(chosen):
            targets=src[chosen].galactic.cartesian.xyz.value.T
            ids=np.unique(np.concatenate([region(v,radius=14) for v in targets]))
            download(b,ids,stem="point")
            with np.load(CACHE/f"point{b}.npz") as d:
                sky2=vectors(d["pixel"],11)
                fac=1 if b==545 else (contrast(b,TG+1e-4)-contrast(b,TG-1e-4))/2e-4*1e20
                maps2=d["I"].astype(float)*fac
        controls=cfg.query("control==2")
        ids=loc[controls.index].match_to_catalog_sky(src)[0]
        for i in np.unique(np.r_[ids,np.flatnonzero(nearby),chosen]):
            initial=i in ids
            row=data.iloc[i]
            if initial:
                name=controls.name.iloc[np.where(ids==i)[0][0]]
                observed=field.query("GHz==@b and name==@name").iloc[0].max_Jy
            else:
                center=src[i].galactic.cartesian.xyz.value
                if i in chosen:
                    xy,vals=patch(sky2,maps2,center)
                else:
                    xy,vals=patch(sky,maps[:,k],center)
                obs,_=fits(xy,vals,trials=trials)
                observed=max(obs[0])
            result.append(dict(source=row.source,GHz=b,original=initial,compact=good.iloc[i],
                               added=(i in chosen),reported=row.reported,
                               width=row.width,det_Jy=row.det/1e3,psf_Jy=row.psf/1e3,
                               aper_Jy=row.aper/1e3,measured_Jy=observed,ratio=observed*1e3/row.psf))
    out=pd.DataFrame(result)
    print(out[out.original].to_string(index=False))
    print(out[out.compact].groupby("GHz").ratio.describe())
    out.to_csv("checks.csv",index=False,float_format="%.8g")


if __name__=="__main__":
    run()
