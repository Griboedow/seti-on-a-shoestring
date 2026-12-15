"""Reduce the Breakthrough Listen L-band hit list, including OFF positions.
Original release https://seti.berkeley.edu/lband2017/downloads.html (CC BY 4.0).
Range requests allow resuming incomplete downloads without a second 11 GB file.
"""
import io, time, json, hashlib, requests
import pandas as pd
import numpy as np
from pathlib import Path
ROOT=Path(__file__).resolve().parent
URL='http://blpd0.ssl.berkeley.edu/lband2017/All_hits_turbo_seti.csv'
SIZE=10774706331
STEP=64*1024**2
def download(first=0,last=None):
    dest=ROOT/'reduced'
    dest.mkdir(exist_ok=True)
    s=requests.Session()
    for i in range(0,(SIZE+STEP-1)//STEP)[first:last]:
        lo=i*STEP
        p=dest/f'{i:03}.npz'
        if p.exists(): continue
        hi=min(SIZE-1,lo+STEP-1)
        for retry in range(6):
            try:
                # Read up to and including the last record starting inside this range.
                start=max(0,lo-1)
                stop=min(SIZE-1,hi+4096)
                r=s.get(URL,headers={'Range':f'bytes={start}-{stop}'},timeout=(12,90))
                if r.status_code!=206 or r.headers.get('Content-Range')!=f'bytes {start}-{stop}/{SIZE}':
                    raise IOError((r.status_code,r.headers))
                b=r.content
                assert len(b)==stop-start+1
                break
            except (requests.RequestException,AssertionError,IOError):
                if retry==5: raise
                time.sleep(2**retry)
        begin=b.index(b'\n')+1
        end=len(b) if hi==SIZE-1 else b.index(b'\n',hi-start)+1
        data=b[begin:end]
        d=pd.read_csv(io.BytesIO(data),header=None,usecols=[0,3,4,6,11,13,15,16,20,21])
        d.columns=['row','dec','drift','freq','mjd','ra','snr','name','run','status']
        assert np.all(np.diff(d.row)==1)
        meta=['mjd','ra','dec','name','run','status']
        k=d.groupby(meta,sort=False,dropna=False).ngroup().to_numpy(np.int32)
        obs=d[meta].iloc[np.r_[True,np.diff(k)!=0]].drop_duplicates().reset_index(drop=True)
        assert np.array_equal(obs.mjd.to_numpy()[k],d.mjd)
        out=dict(start=d.row.iloc[0],freq=np.rint(d.freq*1e6).to_numpy(np.int32),drift=d.drift.to_numpy(np.float32),snr=d.snr.to_numpy(np.float32),idx=k,obs=np.array(obs.to_json(orient='records',double_precision=15)),sha256=hashlib.sha256(data).hexdigest())
        with p.with_suffix('.tmp').open('wb') as f: np.savez_compressed(f,**out)
        p.with_suffix('.tmp').replace(p)
        print(time.strftime('%H:%M:%S'),p.name,len(d),len(obs),d.row.iloc[-1],flush=True)
def xhip():
    path=ROOT/'xhip.tsv'
    if path.exists(): return
    q={'-source':'V/137D/XHIP','-out':'HIP,RAJ2000,DEJ2000,RV,e_RV,q_RV','-out.max':'unlimited','RV':'!=','-out.form':'TSV'}
    for host in ['vizier.cfa.harvard.edu','vizier.cds.unistra.fr']:
        try:
            r=requests.get('https://'+host+'/viz-bin/asu-tsv',params=q,timeout=60)
            r.raise_for_status()
            if r.text.count('\n')>40000 and 'HIP' in r.text:
                path.write_bytes(r.content)
                print(r.url,flush=True)
                return
        except requests.RequestException: pass
    raise IOError('XHIP query failed')
if __name__=='__main__':
    download()
    xhip()

