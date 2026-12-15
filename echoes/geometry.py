"""Geometric delay bounds for nearby cataloged planets in selected fields."""
from pathlib import Path
import numpy as np,pandas as pd,requests,io
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.constants import c,au
def main():
    q="select pl_name,tic_id,ra,dec,sy_dist,pl_orbper,pl_orbsmax,pl_orbeccen,pl_radj,tran_flag from pscomppars where sy_dist<15"
    url="https://exoplanetarchive.ipac.caltech.edu/TAP/sync"
    resp=requests.get(url,params={"query":q,"format":"csv"},timeout=45)
    resp.raise_for_status()
    Path("planet_query.txt").write_text(resp.url+"\n")
    planets=pd.read_csv(io.BytesIO(resp.content))
    targets=pd.read_csv("targets.csv").query("keep")
    selected=[]
    for r in targets.itertuples():
        sep=SkyCoord(planets.ra.to_numpy(),planets.dec.to_numpy(),unit='deg').separation(SkyCoord(r.ra,r.dec,unit='deg')).arcsec
        pick=(sep<=30.) | planets.tic_id.isin([f"TIC {r.TIC}",f"TIC {r.alternate}"])
        if not pick.any():continue
        d=planets.loc[pick].copy()
        d['field']=r.Name
        d['separation_as']=sep[pick]
        d['max_delay_circular_s']=2.*d.pl_orbsmax*(au/c).to_value(u.s)
        d['limit_bound_orbit_s']=2.*d.max_delay_circular_s
        d['max_delay_at_reported_e_s']=d.max_delay_circular_s*(1.+d.pl_orbeccen)
        selected.append(d)
    table=pd.concat(selected)
    table.to_csv("planet_delays.csv",index=False,float_format="%.8g")
    print(table[["field","pl_name","pl_orbsmax","pl_orbeccen","max_delay_circular_s","limit_bound_orbit_s","separation_as"]].round(3).to_string(index=False))
if __name__=="__main__":main()
