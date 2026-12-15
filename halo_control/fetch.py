"""Fetch the K2 target pixels for the named comparison campaigns only."""
from sample import ROOT, SCR, pd, requests
from datetime import datetime,timezone
import hashlib
import time, re
from urllib3.util.retry import Retry

NAMES=['HD 137496 b','K2-406 b','HD 80653 b','K2-291 b','K2-222 b','K2-292 b','K2-330 b',
       'HD 106315 b','HD 106315 c','Wolf 503 b','HD 89345 b']
BASE='https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/'

def cases():
    df=pd.read_csv(ROOT/'archive.csv').set_index('pl_name').loc[NAMES].copy()
    df.loc['K2-406 b','pl_trandur']=4.8
    df['depth']=df.pl_trandep.fillna(100*df.pl_ratror**2)*.01
    df['id']=df.epic_hostname.str.split().str[-1]
    df['k2_campaigns']=df.k2_campaigns.str.split(', ')
    df=df.explode('k2_campaigns')
    df['segment']=df.k2_campaigns.map(lambda x:f'c{int(x):02}' if int(x)!=10 else 'c102')
    df['file']='ktwo'+df.id+'-'+df.segment+'_lpd-targ.fits.gz'
    assert len(df)==12 and df.file.nunique()==11
    return df.reset_index()

def fetch():
    s=requests.Session()
    s.mount('https://',requests.adapters.HTTPAdapter(max_retries=Retry(total=4,backoff_factor=2,
                   status_forcelist=[429,500,502,503,504])))
    info=[]
    for row in cases().drop_duplicates('file').itertuples():
        p=SCR/row.file
        x=row.id
        url=BASE+f'c{int(row.segment[1:])}/{x[:4]}00000/{x[4:6]}000/{row.file}'
        if not p.exists():
            r=s.get(url,timeout=(20,120))
            print(r.status_code,url,flush=True)
            r.raise_for_status()
            assert r.content[:2]==b'\x1f\x8b'
            p.write_bytes(r.content)
            time.sleep(.6)
        with p.open('rb') as f:
            sha=hashlib.file_digest(f,'sha256').hexdigest()
        info.append(dict(file=row.file,url=url,bytes=p.stat().st_size,sha256=sha))
        print(datetime.now(timezone.utc).isoformat(timespec='seconds'),row.file,info[-1]['bytes'])
        pd.DataFrame(info).to_csv(ROOT/'inputs.csv',index=False)

if __name__=='__main__':
    fetch()
