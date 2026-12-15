"""One fixed-frequency follow-up outside the eight complete hit-list cadences."""
from collect import index,Remote,h5py
from stack import *
from remote_h5 import cutout
from datetime import datetime,timezone
import time,traceback
OUT=SCR/'ninth'
OUT.mkdir(exist_ok=True)
RUN='AGBT16A_999_210'
START=57540+53280/86400
J=77854
assert abs(GRID[J]-1420503996.4)<.01

def records():
    if (ROOT/'ninth_archive.csv').exists():return pd.read_csv(ROOT/'ninth_archive.csv')
    s=pd.read_csv(ROOT.parent/'network'/'scans.csv')
    obs=s[(s.run==RUN)&(s.mjd<START)].sort_values('mjd').tail(6)
    pts=[(x['name'],x.mjd) for _,x in obs.iterrows()]+[('HIP114622',START)]
    rows=[]
    for i,(name,t) in enumerate(pts):
        dest=OUT/(name+'.json')
        if not dest.exists():
            dest.write_text(json.dumps(index(name)))
            time.sleep(2.)
        matching=[r for r in json.loads(dest.read_text()) if abs(r['mjd']-t)*86400<1.1]
        if len(matching)!=1:
            print(name,t,'matches',len(matching),flush=True)
            if i==6:raise ValueError('Missing target file')
            continue
        r=matching[0]
        assert RUN in r['url']
        with Remote(r,cache=OUT/'ranges',limit=1000000) as remote:
            with h5py.File(remote,'r') as hd:
                assert isinstance(hd.get('data',getlink=True),h5py.HardLink)
                d=hd['data']
                a=d.attrs
                n=d.shape[0]
                src=a['source_name']
                if isinstance(src,bytes):src=src.decode()
                assert src.upper()==name and abs(a['tstart']-t)*86400<1.1
                ra,dec=a['src_raj'],a['src_dej']
                # The HDF5 conversion stores hours and degrees as decimals.
                assert 0<=ra<=24 and abs(dec)<=90
                ra=15*ra
                dr=np.deg2rad(ra-348.3375)
                aa,bb=np.deg2rad([dec,57.1693])
                distance=np.rad2deg(np.arccos(np.clip(np.sin(aa)*np.sin(bb)+np.cos(aa)*np.cos(bb)*np.cos(dr),-1,1)))
                assert (distance<.05 if i==6 else distance>.20)
                meta=dict(ordinal=i,nt=n,ra=ra,dec=dec,separation_deg=distance,tsamp=a['tsamp'],
                          tstart=a['tstart'],fch1=a['fch1'],foff=a['foff'],chunk=d.chunks[-1])
                print(name,n,round(distance,3),meta['foff'],meta['tsamp'],flush=True)
                rows.append(dict(**meta,**r))
        time.sleep(1.)
    q=pd.DataFrame(rows)
    q.to_csv(ROOT/'ninth_archive.csv',index=False)
    return q

def download(r):
    dest=OUT/f'scan_{r.ordinal}.npz'
    if not dest.exists():
        width=2*int(np.ceil(.9/abs(r.foff)))
        assert 1<r.nt<90 and width<1048576
        f,y,h=cutout(r._asdict(),1420.35,channels=width,rows=range(r.nt),cache=OUT/'ranges',limit=310000000)
        assert np.isfinite(y).all() and np.all(np.diff(f)>0)
        assert abs(h['tstart']-r.tstart)<1.e-9
        with dest.with_suffix('.tmp').open('wb') as b:
            np.savez(b,power=y,frequency_MHz=f)
        dest.with_suffix('.tmp').replace(dest)
        print(datetime.now(timezone.utc),r.ordinal,r.source,len(f),r.nt,h['downloaded_bytes'],flush=True)
        time.sleep(10.)
    return dest

def score(r):
    with np.load(download(r)) as z:
        y=z['power'];f=z['frequency_MHz']*1.e6
    step=(f[-1]-f[0])/(len(f)-1)
    t=r.tstart+(np.arange(r.nt)[:,None]+np.array([0.,.5,1.])[None,:])*r.tsamp/86400
    model=frequency_ratio(t,'star')
    scans=[];receiver=[]
    for i,power in enumerate(y):
        z,_=normalize(power)
        scans.append(row_score(z,f[0],step,model[i]))
        receiver.append(row_score(z,f[0],step,np.ones(3)))
    a=np.stack(scans)
    parts=[robust(x.sum(axis=0,dtype='f8')) for x in np.array_split(a,2)]
    total=robust(a.sum(axis=0,dtype='f8'))
    fixed=robust(np.stack(receiver).sum(axis=0,dtype='f8'))
    local=np.where(abs(GRID-GRID[J])<=500)[0]
    best=local[np.argmax(total[local])]
    rec=dict(ordinal=r.ordinal,source=r.source,nt=r.nt,reference_hz=GRID[J],
        initial_hz=GRID[J]*model[0,0],final_hz=GRID[J]*model[-1,-1],
        score=total[J],rank_fraction=np.mean(total>=total[J]),first=parts[0][J],second=parts[1][J],
        n_positive=int((a[:,J]>0).sum()),receiver=fixed[J],diagnostic_peak_offset=GRID[best]-GRID[J],
        diagnostic_peak=total[best],sha256=hashlib.sha256(y.astype('<f4').tobytes()).hexdigest())
    details=pd.DataFrame(dict(ordinal=r.ordinal,row=np.arange(r.nt),mid_mjd=t[:,1],
                   expected_hz=GRID[J]*model[:,1],response=a[:,J]))
    profile=pd.DataFrame(dict(ordinal=r.ordinal,offset=GRID[local]-GRID[J],score=total[local]))
    return rec,total,details,profile

def main():
    q=records()
    if '--headers' in sys.argv:return
    allrows=[]
    for r in q.itertuples(index=False):
        for attempt in range(3):
            try:
                allrows.append(score(r))
                break
            except Exception:
                traceback.print_exc()
                if attempt==2:raise
                time.sleep(60)
    rec=pd.DataFrame([x[0] for x in allrows])
    rec.to_csv(ROOT/'ninth_scores.csv',index=False,float_format='%.13g')
    for col,name in [(2,'rows'),(3,'profiles')]:
        pd.concat([x[col] for x in allrows]).to_csv(ROOT/f'ninth_{name}.csv',index=False,float_format='%.13g')
    controls=robust(np.stack([x[1] for x in allrows[:-1]]).sum(axis=0))
    p=(controls>=controls[J]).mean()
    target=rec.iloc[-1]
    result=dict(reference_hz=GRID[J],target=float(target.score),n_controls=len(q)-1,
       control_total=float(controls[J]),control_rank_fraction=float(p),max_control=float(rec.iloc[:-1].score.max()),
       supports=bool(target.rank_fraction<=.01 and min(target['first'],target['second'])>0 and
        target.score>rec.iloc[:-1].score.max() and p>.01 and len(q)==7))
    print(rec[['ordinal','source','score','rank_fraction','first','second']].round(4).to_string(index=False))
    print(result)
    (ROOT/'ninth_result.json').write_text(json.dumps(result,indent=2))
if __name__=='__main__':main()
