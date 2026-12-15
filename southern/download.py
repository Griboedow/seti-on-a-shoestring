"""Acquire the two precomputed passbands, one scan at a time."""
from forecast import *
from datetime import datetime,timezone
import traceback

def stamp():return datetime.now(timezone.utc)
def get(r,h):
    p=SCR/f'{r.key}_{r.band}.npz'
    if p.exists():return
    with Parkes(h,limit=85_000_000) as stream:
        with h5py.File(stream,'r') as hd:
            assert isinstance(hd.get('data',getlink=True),h5py.HardLink)
            a=hd['data']
            assert a.shape==(h['nt'],1,h['channels']) and a.dtype==np.dtype('<f4')
            assert a.chunks==(1,1,1048576)
            assert abs(a.attrs['tstart']-h['tstart'])<1.e-9 and abs(a.attrs['foff']-h['foff'])<1.e-14
            assert 0<r.first<r.stop<a.shape[-1] and r.stop-r.first<=400_000
            assert r.first//a.chunks[-1]==(r.stop-1)//a.chunks[-1]
            y=a[:ROWS,0,r.first:r.stop]
            assert y.shape==(ROWS,r.stop-r.first)
            finite=np.isfinite(y).all(axis=1)
            valid=finite&(np.nanstd(y,axis=1)>0)
            meta=dict(key=r.key,band=r.band,native_first=r.first,native_stop=r.stop,rows=ROWS,
                valid_rows=int(valid.sum()),median=float(np.nanmedian(y)),min_power=float(np.nanmin(y)),
                max_power=float(np.nanmax(y)),sha256=hashlib.sha256(y.astype('<f4').tobytes()).hexdigest())
            print(stamp().isoformat(timespec='seconds'),r.key,r.band,h['target'],stream.total,
                meta['valid_rows'],meta['median'],flush=True)
    with p.with_suffix('.tmp').open('wb') as b:
        np.savez(b,power=y,valid=valid)
    p.with_suffix('.json').write_text(json.dumps(meta))
    p.with_suffix('.tmp').replace(p)

def main():
    q=pd.read_csv(ROOT/'forecast.csv')
    s=pairs().set_index('key')
    if '--late' not in sys.argv:q=q[q.split=='early']
    else:
        assert (ROOT/'early.csv').exists()
        q=q[q.split=='late']
    if '--one' in sys.argv:q=q.head(1)
    records=[]
    for rep in range(3):
        for r in q.itertuples():
            if stamp()>=datetime(2026,12,16,0,0,tzinfo=timezone.utc):return
            p=SCR/f'{r.key}_{r.band}.npz'
            if p.exists():continue
            try:get(r,s.loc[r.key].to_dict())
            except Exception:
                traceback.print_exc()
                print(stamp(),r.key,r.band,'retry required',flush=True)
                if '--one' in sys.argv:raise
                time.sleep(120.)
            if '--one' not in sys.argv:time.sleep(16.)
    if '--one' in sys.argv:return
    for r in q.itertuples():
        p=SCR/f'{r.key}_{r.band}.json'
        if p.exists():records.append(json.loads(p.read_text()))
    print('Saved',len(records),'of',len(q),flush=True)
    if len(records)==len(q):
        pd.DataFrame(records).to_csv(ROOT/('manifest_late.csv' if '--late' in sys.argv else 'manifest_early.csv'),index=False)
if __name__=='__main__':main()
