"""Read the sixteenth integration alone, retaining the exact original bands."""
from download import *
EXTRA=SCR/"last"
EXTRA.mkdir(exist_ok=True)

def get_row(a,r):
    path=EXTRA/f"{r.key}_{r.band}.npy"
    if not path.exists():
        assert a.shape==(16,1,250609664) and a.chunks==(1,1,1048576)
        assert r.first//a.chunks[-1]==(r.stop-1)//a.chunks[-1]
        y=a[15,0,r.first:r.stop]
        assert np.isfinite(y).all() and np.std(y)>0
        with path.with_suffix(".tmp").open("wb") as fp:np.save(fp,y)
        path.with_suffix(".tmp").replace(path)
    y=np.load(path)
    assert y.shape==(r.stop-r.first,)
    return dict(key=r.key,band=r.band,row=15,first=r.first,stop=r.stop,
        median=float(np.median(y)),sha256=hashlib.sha256(y.astype("<f4").tobytes()).hexdigest())

def run():
    target=pairs()
    assert len(target)==50 and (target.nt==16).all()
    g=pd.read_csv(ROOT/"forecast.csv")
    records=[]
    for h in target.to_dict("records"):
        rows=list(g[g.key==h["key"]].itertuples())
        files=[EXTRA/f"{r.key}_{r.band}.npy" for r in rows]
        if all(p.exists() for p in files):
            records.extend(get_row(None,r) for r in rows)
            continue
        for n in range(4):
            try:
                with Parkes(h,limit=24_000_000) as stream:
                    with h5py.File(stream,"r") as hd:
                        assert isinstance(hd.get("data",getlink=True),h5py.HardLink)
                        data=hd["data"]
                        assert abs(data.attrs["tstart"]-h["tstart"])<1.e-9
                        record=[get_row(data,r) for r in rows]
                        print(stamp().isoformat(timespec="seconds"),h["key"],stream.total,flush=True)
                records.extend(record)
                break
            except Exception:
                traceback.print_exc()
                if n==3:raise
                time.sleep(20*(n+1))
        time.sleep(4)
    assert len(records)==100
    pd.DataFrame(records).to_csv(ROOT/"manifest_last.csv",index=False,lineterminator="\n")
    print("Saved",len(records),"last rows")

if __name__=="__main__":run()
