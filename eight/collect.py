"""Identify the eight HIP 114622 cadences and read only preselected frequency blocks."""
import sys,json,time,hashlib
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'offcheck'))
from remote_h5 import index,Remote,h5py
HI=1420.40575177
def catalog():
    if (ROOT/'archive.csv').exists():return pd.read_csv(ROOT/'archive.csv')
    s=pd.read_csv(ROOT.parent/'network'/'scans.csv')
    on=s[s.on&(s.name=='HIP114622')].sort_values('mjd')
    assert len(on)==24
    keep=[]
    for num,(i,r) in enumerate(on.iterrows()):
        off=s[~s.on&(s.run==r.run)&s.mjd.between(r.mjd,r.mjd+600/86400)]
        assert len(off)==1
        for seq,j in enumerate((i,int(off.index[0]))):
            t=s.loc[j]
            f=SCR/(t['name']+'.json')
            if not f.exists():
                for rep in range(3):
                    try:
                        rows=index(t['name'])
                        assert rows
                        f.write_text(json.dumps(rows));break
                    except Exception:
                        if rep==2:raise
                        time.sleep(20)
                time.sleep(2.)
            q=pd.DataFrame(json.loads(f.read_text()))
            matches=q[abs(q.mjd-t.mjd)*86400<=1.1]
            if len(matches)!=1:
                print(j,t['name'],len(matches),q.mjd.to_list(),flush=True)
                continue
            u=matches.to_dict('records')[0]
            key=f's{num//3:02d}_{2*(num%3)+seq}'
            row=dict(key=key,session=num//3,part=2*(num%3)+seq,scan=j,run=t.run,
                     log_mjd=t.mjd,ra=t.ra_deg,dec=t.dec_deg,**u)
            keep.append(row)
            print(key,j,t['name'],round(t.mjd,6),u['bytes'],flush=True)
    assert len(keep)==48
    df=pd.DataFrame(keep)
    df.to_csv(ROOT/'archive.csv',index=False)
    return df
def details(row):
    with Remote(row,cache=SCR/'ranges',limit=1_000_000) as r:
        with h5py.File(r,'r') as hd:
            assert isinstance(hd.get('data',getlink=True),h5py.HardLink)
            d=hd['data']
            hdr=d.attrs
            assert d.ndim==3 and d.shape[1]==1 and d.dtype==np.dtype('<f4')
            assert d.chunks[0:2]==(1,1)
            freq,step=float(hdr['fch1']),float(hdr['foff'])
            source=hdr['source_name'];source=source.decode() if isinstance(source,bytes) else source
            assert source.upper()==row['source'].upper()
            assert abs(float(hdr['tstart'])-row['log_mjd'])*86400<1.1
            n=d.chunks[-1]
            ix=int(np.floor((HI-freq)/step/n))*n
            return dict(key=row['key'],fch1=freq,foff=step,nt=d.shape[0],channels=d.shape[-1],
                 chunk=n,tstart=float(hdr['tstart']),tsamp=float(hdr['tsamp']),native_index=ix,
                 first_MHz=freq+(ix+n-1)*step,last_MHz=freq+ix*step)
def inspect():
    a=catalog()
    out=[]
    for row in a.to_dict('records'):
        f=SCR/(row['key']+'_header.json')
        if not f.exists():
            for n in range(3):
                try:f.write_text(json.dumps(details(row)));break
                except Exception:
                    if n>=2:raise
                    time.sleep(20)
            time.sleep(1.5)
        h=json.loads(f.read_text())
        print(row['key'],h['nt'],h['chunk'],h['first_MHz'],h['last_MHz'],flush=True)
        out.append(h)
    b=pd.DataFrame(out)
    b.to_csv(ROOT/'headers.csv',index=False)
    return a.merge(b,validate='one_to_one')
if __name__=='__main__':inspect()
