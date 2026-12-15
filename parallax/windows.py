"""One displaced control per timed window, chosen before imaging the extension."""
from images import ROOT,SCR,verify,np,pd,save,sys,hashlib,time,cutout
from astropy.time import Time
import json

def plan():
    verify()
    q = pd.read_csv(ROOT/'sequence.csv')
    d = pd.read_csv(ROOT/'overlap.csv')
    x = d.merge(q[q.reason=='predict'],on=['source_id','event'],validate='one_to_one')
    x = x.sort_values(['rank','source_id'],ascending=[False,True]).reset_index(drop=True)
    top = pd.read_csv(ROOT/'predictions.csv')
    assert x.source_id.iloc[:64].tolist()==top.source_id.tolist()
    assert len(x)==137
    x['held'] = x.index>=64
    x['shift'] = [int(np.random.default_rng([72087,s,e]).choice([-1,1])) for s,e in zip(x.source_id,x.event)]
    cols = ['source_id','event','held','sector','camera','ccd','ra_now','dec_now','tdb','shift','lo_sec','hi_sec','forecast','rate']
    save(x[cols],'windows.csv')

def get(r,shift):
    prefix = 'control' if shift else 'images'
    p = SCR/f'{prefix}_{r.source_id}_{r.event}.npz'
    if not p.exists():
        assert shift or r.held
        a = cutout(r.sector,r.camera,r.ccd,r.tdb+shift,r.ra_now,r.dec_now)
        with p.with_suffix('.tmp').open('wb') as f:
            np.savez_compressed(f,**a)
        p.with_suffix('.tmp').replace(p)
        time.sleep(2.)
    with np.load(p,allow_pickle=False) as d:
        return {k:d[k] for k in d.files}

def run():
    verify()
    x = pd.read_csv(ROOT/'windows.csv')
    done = {}
    calls = [(r,0) for r in x.itertuples() if r.held]+[(r,r.shift) for r in x.itertuples()]
    for attempt in range(3):
        for i,(r,shift) in enumerate(calls):
            if i in done:
                continue
            try:
                a = get(r,shift)
                done[i] = [dict(source_id=r.source_id,event=r.event,shift=shift,offset=j-6,
                        index=a['index'][j],quality=a['quality'][j],start=a['start'][j],end=a['end'][j],
                        url=a['url'][j],sha256=a['sha256'][j]) for j in range(13)]
                print(time.strftime('%H:%M:%S',time.gmtime()),i+1,len(calls),r.source_id,shift,flush=True)
            except Exception as e:
                print(i,type(e).__name__,str(e)[:120],flush=True)
                if attempt==2:
                    raise
                time.sleep(15)
    save(pd.DataFrame([v for j in range(len(calls)) for v in done[j]]),'windows_files.tmp')
    (ROOT/'windows_files.tmp').replace(ROOT/'windows_files.csv')
    verify()

if __name__=='__main__':
    if '--plan' in sys.argv:
        plan()
    else:
        run()
