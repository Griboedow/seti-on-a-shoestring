"""Recompute exposure footprints on the moving position and W2 scan matches."""
import numpy as np
import pandas as pd
from astropy.table import Table
from download import ROOT,SCR,POS

W = pd.read_csv(ROOT.parents[1]/"floor/target.csv").query(
    "run=='neo'").sort_values("mjd").reset_index(drop=True)
assert len(W)==289 and W.scan_id.is_unique
W["visit"] = 1+(W.mjd.diff()>10).cumsum()


def position(label,t):
    y = (np.asarray(t)-57388.5)/365.25
    if label=="control":
        return np.array(POS[label])[:,None]+0*y
    dec = 60.81940106397
    return np.array([91.37515254236+.29018906*y/(3600*np.cos(np.deg2rad(dec))),
                     dec-.78878177*y/3600])


def exposures(label):
    d = Table.read(SCR/f"{label}.tbl",format="ascii.ipac").to_pandas()
    d["mjd"] = d.obsjd-2400000.5+.5*d.exptime/86400
    d["ra"],d["dec"] = position(label,d.mjd)
    def xyz(a,b):
        a,b = np.radians(a),np.radians(b)
        return np.stack([np.cos(a)*np.cos(b),np.sin(a)*np.cos(b),np.sin(b)],axis=-1)
    p = xyz(d.ra,d.dec)
    v = np.stack([xyz(d[f"ra{i}"],d[f"dec{i}"]) for i in range(1,5)],axis=1)
    signs = np.sum(p[:,None,:]*np.cross(v,np.roll(v,1,axis=1)),axis=2)
    inside = (signs>0).all(axis=1)|(signs<0).all(axis=1)
    d = d[inside].sort_values("mjd").copy()
    assert d.filefracday.is_unique
    delta = (d.mjd.to_numpy()[:,None]-W.mjd.to_numpy())*1440
    j = np.abs(delta).argmin(axis=1)
    d["scan"] = W.scan_id.to_numpy()[j]
    d["minutes"] = delta[np.arange(len(d)),j]
    d["good"] = d.infobits<33554432
    return d[["filefracday","field","ccdid","qid","filtercode","mjd","exptime","ra",
              "dec","infobits","good","seeing","maglimit","scan","minutes"]]


if __name__=="__main__":
    for label in POS:
        d=exposures(label)
        print(label,len(d),d.good.sum())
        print(d.iloc[np.argsort(d.minutes.abs())[:8]].to_string(index=False))
