"""Locate short-cadence coverage from mission schedules, without TESS fluxes."""
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from ccd import ROOT,SCR,save
from gaia import sys
sys.path.insert(0,str(ROOT.parent/'footprints'))
from schedule import cached

def unit(ra,dec):
    a,b = np.radians(ra),np.radians(dec)
    return np.c_[np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)]

def run():
    x = pd.read_csv(ROOT/'overlap.csv')
    rows = []
    for sec,d in x.groupby('sector'):
        name = f'sector_{sec:03d}.csv'
        url = f'https://tess.mit.edu/public/target_lists/2m/all_targets_S{sec:03d}_v1.csv'
        stars = pd.read_csv(cached(name,url,reuse=True),comment='#')
        tree = cKDTree(unit(stars.RA,stars.Dec))
        dist,idx = tree.query(unit(d.ra_now,d.dec_now),k=2)
        for r,q,j in zip(d.itertuples(),dist*206264.806,idx):
            if q[0]>3 or q[1]<=3:
                continue
            t = stars.iloc[j[0]]
            if t.Camera!=r.camera or t.CCD!=r.ccd:
                continue
            rows.append(dict(source_id=r.source_id,event=r.event,sector=sec,TICID=int(t.TICID),
                     Tmag=t.Tmag,arcsec=q[0],bjd=r.bjd,relative_g=r.relative_flux_g,
                     relative_rp=r.relative_flux_rp))
    a = pd.DataFrame(rows)
    print(len(a),a.TICID.nunique())
    print(a.head().to_string(index=False))
    save(a,'short.csv')

if __name__ == '__main__':
    run()
