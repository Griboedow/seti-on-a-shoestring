"""Download the three northern MEarth time series selected by source ID."""
from pathlib import Path
import requests,hashlib,time
import pandas as pd,numpy as np
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
URL='https://lweb.cfa.harvard.edu/MEarth/'
SOURCES={'early':'DR2/2008-2010/lc/LSPMJ0605+6049_tel06_2008-2010.txt',
         'later2':'DR11/north2011-2022/lc/LSPMJ0605+6049_tel02_2011-2022.txt',
         'later6':'DR11/north2011-2022/lc/LSPMJ0605+6049_tel06_2011-2022.txt'}
def download():
    records=[]
    for key,s in SOURCES.items():
        dest=SCR/(key+'.txt')
        if not dest.exists():
            r=requests.get(URL+s,timeout=60)
            r.raise_for_status()
            assert len(r.content)<3_000_000 and b'BJD' in r.content
            dest.write_bytes(r.content)
            time.sleep(2.)
        raw=dest.read_bytes()
        records.append(dict(series=key,url=URL+s,bytes=len(raw),sha256=hashlib.sha256(raw).hexdigest()))
        print(key,len(raw))
    pd.DataFrame(records).to_csv(ROOT/'manifest.csv',index=False)
if __name__=='__main__':download()
