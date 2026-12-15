"""Retrieve only calibrated photometry stamps for the selected Kepler star."""
from pathlib import Path
import numpy as np,pandas as pd,requests,hashlib,time,gzip,io,re,json
from astropy.io import fits
import xml.etree.ElementTree as ET
from datetime import datetime,timezone

ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
KIC=5792202
BASE='https://stpubdata.s3.amazonaws.com/'
PREFIX='kepler/public/target_pixel_files/0057/005792202/'
TAGS={1:'2009166043257',2:'2009259160929',3:'2009350155506',4:'2010078095331',5:'2010174085026',
      6:'2010265121752',7:'2010355172524',8:'2011073133259',9:'2011177032512',10:'2011271113734',
      11:'2012004120508',12:'2012088054726',13:'2012179063303',14:'2012277125453',15:'2013011073258',
      16:'2013098041711',17:'2013131215648'}
MONTH={10:['2011208035123','2011240104155','2011271113734'],15:['2012310112549','2012341132017','2013011073258']}

def items(s):
    r=s.get(BASE,params={'list-type':2,'prefix':PREFIX},timeout=90)
    r.raise_for_status()
    files={x.find('{*}Key').text:int(x.find('{*}Size').text) for x in
           ET.fromstring(r.content).findall('{*}Contents')}
    for code,entries in [('l',[(q,0,t) for q,t in TAGS.items()]),
                         ('s',[(q,i+1,t) for q in MONTH for i,t in enumerate(MONTH[q])])]:
        for q,m,tag in entries:
            tail=f'kplr005792202-{tag}_{code}pd-targ.fits.gz'
            yield q,m,BASE+PREFIX+tail,files[PREFIX+tail]

def path(q,m=0):return SCR/f'Q{q:02d}_{m}.fits.gz'

def acquire(s,q,m,url,n):
    dest=path(q,m)
    if not dest.exists():
        r=s.get(url,timeout=(20,140))
        r.raise_for_status()
        assert len(r.content)==n
        dest.write_bytes(r.content)
        time.sleep(2.)
    raw=dest.read_bytes()
    assert len(raw)==n
    with fits.open(io.BytesIO(gzip.decompress(raw))) as h:
        a=h[0].header
        assert a['KEPLERID']==KIC and a['QUARTER']==q and int(a.get('MONTH',m) or 0)==m
        t=h[1].data
        assert np.all(np.diff(t['CADENCENO'])>0)
        return dict(quarter=q,month=m,n=len(t),first=t['CADENCENO'][0],last=t['CADENCENO'][-1],
            channel=a['CHANNEL'],module=a['MODULE'],output=a['OUTPUT'],start=np.nanmin(t['TIME']),
            end=np.nanmax(t['TIME']),url=url,bytes=n,sha256=hashlib.sha256(raw).hexdigest())

def run():
    s=requests.Session()
    rows=[]
    for args in items(s):
        for i in range(4):
            try:
                rows.append(acquire(s,*args))
                break
            except requests.RequestException:
                if i==3:raise
                time.sleep(15*(i+1))
        print(datetime.now(timezone.utc),*args[:2],rows[-1]['n'],flush=True)
    pd.DataFrame(rows).to_csv(ROOT/'manifest.csv',index=False)
if __name__=='__main__':run()
