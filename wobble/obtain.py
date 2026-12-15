"""Download two DR4 astrometric time series and report identifiers and coverage."""
from pathlib import Path
import numpy as np
import pandas as pd
import requests,zipfile,io,time,hashlib
from astropy.io import fits
from astropy.time import Time

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
IDS={'binary':1005873614080407296,'field':1005873579719940736}
URL='https://gea.esac.esa.int/data-server/data'
P=.30992678
T0=2458357.72859
NANODAY=86400.e9

def fetch(source):
    q=dict(RELEASE='Gaia DR4',ID=str(source),RETRIEVAL_TYPE='EPOCH_ASTROMETRY',USE_ZIP_ALWAYS='true',
           FORMAT='fits',DATA_STRUCTURE='DATAMODEL_GAIA',VALID_DATA='false')
    p=SCR/f'{source}.fits'
    if not p.exists():
        for sec in (0,15,45,75):
            time.sleep(sec)
            try:
                r=requests.get(URL,params=q,timeout=(20,125))
                r.raise_for_status()
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    fs=[x for x in z.namelist() if x.lower().endswith('.fits')]
                    assert len(fs)==1
                    buf=z.read(fs[0])
                with fits.open(io.BytesIO(buf)) as h:
                    assert set(h[1].data['source_id'])=={source}
                p.write_bytes(buf)
                break
            except (zipfile.BadZipFile,requests.RequestException) as e:
                print(type(e).__name__,sec,flush=True)
    return p

def main():
    rows=[]
    for name,k in IDS.items():
        p=fetch(k)
        a=fits.getdata(p,1)
        t=np.concatenate([np.asarray(row,dtype=float) for row in a['obs_time_tcb']])/NANODAY
        t=t[(t>1000)&(t<4000)]
        print(name,k,len(a),len(t),np.min(t),np.max(t),flush=True)
        rows.append(dict(name=name,source_id=k,visits=len(a),ccd_times=len(t),min_tcb=np.min(t),max_tcb=np.max(t),
             sha256=hashlib.sha256(p.read_bytes()).hexdigest()))
        pd.DataFrame(rows).to_csv(ROOT/'archive.csv',index=False,float_format='%.15g')

if __name__=='__main__':main()
