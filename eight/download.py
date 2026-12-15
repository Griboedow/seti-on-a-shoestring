"""Read the same 1.8 MHz interval, in scan order, with bounded HDF5 ranges."""
from collect import *
from remote_h5 import cutout
from datetime import datetime,timezone
def now():return datetime.now(timezone.utc)
def path(row):return SCR/(row.key+'.npz')
def get(row):
    p=path(row)
    if p.exists():return
    width=2*int(np.ceil(.9/abs(row.foff)))
    assert 400_000<width<=850_000 and 14<=row.nt<=18
    f,y,h=cutout(row._asdict(),1420.35,channels=width,rows=range(row.nt),cache=SCR/'ranges',limit=145_000_000)
    assert h['tstart']==row.tstart or abs(h['tstart']-row.tstart)<1.e-9
    assert h['nt']==row.nt and y.shape==(row.nt,width) and np.all(np.diff(f)>0)
    assert abs(f[0]-1419.45)<1.e-5 and abs(f[-1]-1421.25)<1.e-5
    with p.with_suffix('.tmp').open('wb') as b:
        np.savez(b,power=y,frequency_MHz=f)
    meta=dict(key=row.key,sha256_power=hashlib.sha256(y.astype('<f4').tobytes()).hexdigest(),
              channels=width,integrations=row.nt,first_MHz=f[0],last_MHz=f[-1])
    p.with_suffix('.json').write_text(json.dumps(meta))
    p.with_suffix('.tmp').replace(p)
    print(now().isoformat(timespec='seconds'),row.key,row.source,h['downloaded_bytes'],flush=True)
def main():
    q=catalog().merge(pd.read_csv(ROOT/'headers.csv'),validate='one_to_one')
    assert len(q)==48 and q.key.is_unique
    if '--one' in sys.argv:q=q.head(1)
    for rep in range(3):
        for row in q.itertuples(index=False):
            if path(row).exists():continue
            if '--campaign' in sys.argv and now()>=datetime(2026,12,16,0,0,tzinfo=timezone.utc):return
            try:get(row)
            except Exception:
                import traceback
                print(now(),row.key,'ERROR',flush=True)
                traceback.print_exc()
                if '--one' in sys.argv:raise
                time.sleep(60)
            if '--one' not in sys.argv:time.sleep(12)
    out=[json.loads(path(r).with_suffix('.json').read_text()) for r in q.itertuples() if path(r).exists()]
    if len(out)==48:pd.DataFrame(out).to_csv(ROOT/'manifest.csv',index=False)
    print('Saved',len(out),'of',len(q),flush=True)
if __name__=='__main__':main()
