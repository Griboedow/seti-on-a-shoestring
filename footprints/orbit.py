"""Geometric JPL TESS state vectors, ICRF, in AU and TDB days from JD 2457000."""
from events import ROOT,SCR,requests,hashlib
import numpy as np,pandas as pd,time
from scipy.interpolate import CubicHermiteSpline
from astropy.constants import c
import astropy.units as u
C=c.to_value(u.au/u.day)
SOURCE='https://ssd.jpl.nasa.gov/api/horizons.api'
START=1320
STOP=4270

def get(a,b,s):
    p=SCR/f'jpl_{a}_{b}.txt'
    arg=dict(COMMAND='-95',OBJ_DATA='NO',MAKE_EPHEM='YES',EPHEM_TYPE='VECTORS',
             CENTER='@0',REF_PLANE='FRAME',REF_SYSTEM='ICRF',OUT_UNITS='AU-D',
             VEC_CORR='NONE',VEC_TABLE='2',CSV_FORMAT='YES',TIME_TYPE='TDB',
             START_TIME=f'JD{2457000+a}',STOP_TIME=f'JD{2457000+b}',STEP_SIZE='2h')
    params={k:f"'{v}'" for k,v in arg.items()}
    params['format']='text'
    url=requests.Request('GET',SOURCE,params=params).prepare().url
    if not p.exists():
        for trial in range(4):
            time.sleep(3.+30*trial)
            try:
                reply=s.get(url,timeout=(22,180))
                reply.raise_for_status()
                if '$$SOE' not in reply.text:raise ValueError(reply.text[:420])
                assert '$$EOE' in reply.text
                p.write_bytes(reply.content)
                break
            except requests.RequestException:
                if trial==3:raise
    raw=p.read_text()
    assert 'TESS' in raw and 'Solar System Barycenter' in raw
    rows=raw.split('$$SOE')[1].split('$$EOE')[0].strip().splitlines()
    data=np.array([[float(f[0])-2457000.,*map(float,f[2:8])] for f in (x.split(',') for x in rows)])
    assert np.isfinite(data).all() and len(data)==(b-a)*12+1
    np.testing.assert_allclose(data[:,0],a+np.arange(len(data))/12,rtol=0.,atol=2.e-8)
    data[:,0]=a+np.arange(len(data))/12
    h=hashlib.sha256(raw.split('$$SOE')[1].split('$$EOE')[0].strip().encode()).hexdigest()
    print(a,b,len(data),h[:12],flush=True)
    return data,dict(start=a,end=b,url=url,rows=len(data),vectors_sha256=h)

def build():
    s=requests.Session()
    series=[]
    manifest=[]
    for a in range(START,STOP,750):
        d,meta=get(a,min(a+750,STOP),s)
        if series:
            np.testing.assert_allclose(series[-1][-1],d[0],rtol=0.,atol=1.e-11)
            d=d[1:]
        series.append(d)
        manifest.append(meta)
    q=np.vstack(series)
    radius=np.linalg.norm(q[:,1:4],axis=1)
    assert radius.min()>.95 and radius.max()<1.05
    pd.DataFrame(manifest).to_csv(ROOT/'vectors.csv',index=False,lineterminator='\n')
    np.savez_compressed(ROOT/'trajectory.npz',state=q)
    return q

def orbit():
    path=ROOT/'trajectory.npz'
    if path.exists():
        with np.load(path,allow_pickle=False) as data:a=data['state']
    else:a=build()
    return CubicHermiteSpline(a[:,0],a[:,1:4],a[:,4:7],axis=0,extrapolate=False)

if __name__=='__main__':build()
