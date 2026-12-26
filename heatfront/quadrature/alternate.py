"""Reproduce the alternate SVO TESS response under two conventions."""
import hashlib
import sys

from astropy.io.votable import parse_single_table
import numpy as np
import pandas as pd
import requests

from retrieve import CACHE,get
from spectral import compute


def response():
    p=CACHE/"svo.xml"
    if not p.exists():
        p.parent.mkdir(exist_ok=True)
        ans=requests.get("https://svo2.cab.inta-csic.es/theory/fps/fps.php?ID=TESS/TESS.Red",timeout=(15,60))
        ans.raise_for_status()
        p.write_bytes(ans.content)
    m=parse_single_table(p).to_table()
    r=np.array([np.array(m["Wavelength"])/10,np.array(m["Transmission"])])
    digest=hashlib.sha256(r.astype("<f8").tobytes()).hexdigest()
    assert digest=="de72e9aae98a5f600925d3942bbfc135161364462692ce78333c56cd012fce24"
    return {"direct":r,"energy":np.array([r[0],r[1]*800/r[0]])}


if __name__=="__main__":
    if not get(["xpdr3.zip"]):
        raise SystemExit(1)
    runs=[]
    for name,r in response().items():
        tab=compute(r,True,"--phoenix" in sys.argv,False)
        runs.append(tab.assign(response=name))
    pd.concat(runs).to_csv("alternate.csv",index=False,float_format="%.9g")
