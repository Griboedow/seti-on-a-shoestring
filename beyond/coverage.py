"""Choose the best-aligned triples using only the telescope log and file index."""
from align import ROOT,SCR,sky,np,pd,sys,json,save,HI
import requests,time
sys.path.insert(0,str(ROOT.parent/'offcheck'))
from remote_h5 import Remote,h5py

def files(name):
    p=SCR/(name+'.json')
    if not p.exists():
        time.sleep(2.)
        r=requests.get('https://seti.berkeley.edu/opendata/api/query-files',params={'target':name},timeout=(12,60))
        r.raise_for_status()
        d=[dict(url=x['url'],bytes=x['size'],md5=x['md5sum'],mjd=x['mjd'],source=x['target'])
           for x in r.json()['data'] if x['telescope']=='GBT' and x['target']==name
           and x['url'].endswith('gpuspec.0000.h5')]
        p.write_text(json.dumps(d))
    return json.loads(p.read_text())

def plan():
    log=sky.scans()
    rays=pd.read_csv(ROOT/'rays.csv')
    rows=[]
    for r in rays[rays.on].drop_duplicates('hip').itertuples():
        on=log.loc[log.on&(log.hip==r.hip)].sort_values('mjd').iloc[:3]
        if len(on)!=3 or len(set(on.run))!=1:continue
        scans=[]
        for i,a in on.iterrows():
            off=log[(~log.on)&(log.run==a.run)&log.mjd.between(a.mjd,a.mjd+600./86400.)]
            hit=rays[(rays.scan==i)&(rays.receiver==r.receiver)]
            if len(off)!=1 or len(hit)!=1:break
            j=int(off.index[0])
            scans.extend((i,j))
        if len(scans)!=6:continue
        scans=log.loc[scans]
        if not (np.diff(scans.mjd)>0).all():continue
        data=[]
        for num,t in enumerate(scans.itertuples()):
            match=[x for x in files(t.name) if abs(x['mjd']-t.mjd)*86400.<=1.1]
            if len(match)!=1:break
            z=rays[(rays.scan==scans.index[2*(num//2)])&(rays.receiver==r.receiver)].iloc[0]
            data.append(dict(key=f'h{r.hip}_{num}',hip=r.hip,receiver=r.receiver,
                 part=num,scan=t.Index,log_mjd=t.mjd,target_hz=z.hz,ssb_hz=z.ssb_hz,
                 drift=z.drift,rv_err=z.rv_err,miss_arcmin=r.miss_arcmin,**match[0]))
        if len(data)==6:rows.extend(data)
        print(time.strftime('%H:%M:%S',time.gmtime()),r.hip,len(data),len(rows)//6,flush=True)
        if len(rows)>=6*24:break
    sample=pd.DataFrame(rows)
    assert sample.scan.is_unique and sample.url.is_unique
    save(sample,'archive.csv')

def header(row):
    with Remote(row,cache=SCR/'ranges',limit=1250000) as remote:
        with h5py.File(remote,'r') as hd:
            assert isinstance(hd.get('data',getlink=True),h5py.HardLink)
            a=hd['data']
            src=a.attrs['source_name']
            if isinstance(src,bytes):src=src.decode()
            assert src.upper()==row['source'].upper() and a.ndim==3 and a.shape[1]==1
            assert a.dtype==np.dtype('<f4') and a.chunks[:2]==(1,1)
            freq,step=float(a.attrs['fch1']),float(a.attrs['foff'])
            start,dt=float(a.attrs['tstart']),float(a.attrs['tsamp'])
            assert abs(start-row['log_mjd'])*86400.<=1.1 and step<0 and 14<=a.shape[0]<=18
            return dict(key=row['key'],fch1=freq,foff=step,nt=a.shape[0],channels=a.shape[-1],
                 chunk=a.chunks[-1],tstart=start,tsamp=dt)

def inspect():
    rows=[]
    for r in pd.read_csv(ROOT/'archive.csv').to_dict('records'):
        rows.append(header(r))
        if len(rows)%12==0:print('Headers',len(rows),flush=True)
        time.sleep(2.)
    save(pd.DataFrame(rows),'headers.csv')

if __name__=='__main__':
    if '--headers' in sys.argv:inspect()
    else:plan()
