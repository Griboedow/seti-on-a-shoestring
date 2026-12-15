"""Compute orbital coverage bounds, without reading any observed radio power."""
from archive import *
from reproducibility.frozen_inputs import locked_sha256
from bank.basis import parameters,iter_batches,predict,KEYS,TIMES

def sha(path):
    return locked_sha256(path)

def tracks():
    n=len(parameters())
    path=SCR/"multipliers.npy"
    if not path.exists():
        a=np.lib.format.open_memmap(path.with_suffix(".tmp"),mode="w+",dtype="f8",shape=(n,48,3))
        for idx,p,q in iter_batches(256):
            a[idx]=q
            if idx[0]%5120==0:print(utc().isoformat(timespec="seconds"),idx[0],n,flush=True)
        a.flush()
        del a
        path.with_suffix(".tmp").replace(path)
    return np.load(path,mmap_mode="r")

def bounds():
    g=pd.read_csv(ROOT/"forecast.csv").iloc[:48]
    assert tuple(g.key)==KEYS
    q=tracks()
    assert len(q)==59411 and np.allclose(q[0],frequency_ratio(TIMES,"b"),atol=2.e-15,rtol=0.)
    out=[]
    for i,r in enumerate(g.itertuples()):
        span=r.nt*r.tsamp
        a=q[:,i,:]
        mid=a[:,1]*CENTER
        drift=(a[:,2]-a[:,0])*CENTER/span
        bend=((a[:,2]+a[:,0])*.5-a[:,1])*CENTER
        xmax=np.max(abs(mid-mid[0]))+100000.*a[:,1].max()
        assert xmax+np.max(abs(drift))*span*.5+4000<169980
        out.append(dict(key=r.key,midpoint_hz=mid[0],min_offset_hz=(mid-mid[0]).min(),
               max_offset_hz=(mid-mid[0]).max(),min_rate=drift.min(),max_rate=drift.max(),
               nominal_rate=drift[0],nominal_bend=bend[0],max_bend_error=max(abs(bend-bend[0])),
               max_midpoint_hz=xmax))
    table=pd.DataFrame(out)
    table.to_csv(ROOT/"bounds.csv",index=False,lineterminator="\n")
    print(table.agg({"min_offset_hz":"min","max_offset_hz":"max","min_rate":"min",
          "max_rate":"max","max_bend_error":"max","max_midpoint_hz":"max"}).to_string())

if __name__=="__main__":bounds()
