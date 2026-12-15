"""Download a bounded, reproducible CHIME/FRB sample in a single polite stream."""
from pathlib import Path
import pandas as pd,numpy as np,h5py,requests,hashlib,time,json,sys,datetime as dt
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'bursts'))
from patterns import get
from waterfalls import BASE
CACHE=ROOT/'scratch'
DEADLINE=dt.datetime(2026,12,16,0,30,58,tzinfo=dt.timezone.utc)
def stamp():return dt.datetime.now(dt.timezone.utc).isoformat(timespec='seconds')
def selection():
    d=get()
    mask=(d.groupby('event_id').event_id.transform('size')==1)&(d.sidelobe_flag==0)&(d.excluded_flag==0)&(d.snr_fitb>=30)&(d.scat_time.fillna(0)<.004)&(d.width_fitb<.003)
    x=d[mask][['tns_name','event_id','repeater_name','snr_fitb','width_fitb','scat_time','dm_fitb','peak_freq','ra','dec']].copy()
    x['source']=x.repeater_name.fillna(x.tns_name)
    x['split']=x.source.map(lambda n:'discovery' if hashlib.sha256(n.encode()).digest()[0]<128 else 'validation')
    x=x.sample(frac=1,random_state=36743).sort_values('split',kind='stable')
    x.to_csv(ROOT/'selection.csv',index=False)
    print(x.groupby('split').agg(dict(source='nunique',event_id='size',scat_time='count')),flush=True)
    return x
def collect(x,deadline=DEADLINE):
    CACHE.mkdir(exist_ok=True)
    session=requests.Session()
    for attempt in range(3):
        for r in x.itertuples():
            if dt.datetime.now(dt.timezone.utc)>=deadline: return
            name=r.tns_name
            p=CACHE/(name+'.h5')
            if p.exists():continue
            u=BASE+name+'_stokesi_dynamic_spectrum.h5'
            tmp=p.with_suffix('.tmp')
            start=time.monotonic()
            try:
                with session.get(u,stream=True,timeout=(12,90)) as response:
                    response.raise_for_status()
                    sha=hashlib.sha256()
                    with tmp.open('wb') as f:
                        for chunk in response.iter_content(2**19):
                            if f.tell()>65_000_000: raise IOError('unexpectedly large file')
                            sha.update(chunk);f.write(chunk)
                with h5py.File(tmp) as f:
                    assert int(f.attrs['event_id'])==r.event_id
                    assert f['data'].shape==f['model'].shape and f['data'].shape[0]==16384
                meta=dict(name=name,url=u,sha256=sha.hexdigest(),size=tmp.stat().st_size,time_utc=stamp())
                (CACHE/(name+'.json')).write_text(json.dumps(meta))
                tmp.replace(p)
                print(stamp(),r.split,name,meta['size'],flush=True)
            except Exception as e:
                print(stamp(),'ERROR',name,str(e)[:250],flush=True)
                if isinstance(e,requests.HTTPError) and e.response.status_code in (403,429,503):
                    time.sleep(120)
            time.sleep(max(0,20-(time.monotonic()-start)))
    print(stamp(),'complete',len(list(CACHE.glob('*.h5'))),flush=True)
if __name__=='__main__':
    x=selection()
    if '--select-only' not in sys.argv:
        collect(x,DEADLINE if '--campaign' in sys.argv else dt.datetime.max.replace(tzinfo=dt.timezone.utc))

