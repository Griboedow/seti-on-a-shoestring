"""Check the channel convention against the two published 10 cm events for this star."""
from search import *
URL = "https://seti.berkeley.edu/listen2019/pks10cm2019_events.csv"

def controls():
    path = SCR/"pks10cm2019_events.csv"
    if not path.exists():
        r = requests.get(URL,timeout=60)
        r.raise_for_status()
        path.write_bytes(r.content)
    data = pd.read_csv(path)
    chosen = data.query("Source == 'HIP113368_S'").copy()
    assert len(chosen)==2 and chosen.FileID.str.contains("57950_71590_").all()
    return chosen, hashlib.sha256(path.read_bytes()).hexdigest()

def subset(r,lo,hi):
    dest = SCR / f"convention_{r.key}_{lo}_{hi}.npy"
    if dest.exists():
        return np.load(dest)
    with Parkes(r.to_dict(),limit=110_000_000) as stream:
        with h5py.File(stream,"r") as hd:
            assert isinstance(hd.get("data",getlink=True),h5py.HardLink)
            a=hd["data"]
            assert a.shape==(r.nt,1,r.channels) and a.dtype==np.dtype("<f4")
            assert a.attrs["tstart"]==r.tstart and np.isclose(a.attrs["foff"],r.foff)
            assert 0<lo<hi<r.channels and lo//a.chunks[-1]==(hi-1)//a.chunks[-1]
            y=a[:,0,lo:hi]
            assert np.isfinite(y).all()
    np.save(dest,y)
    return y

def main():
    ctrl,digest=controls()
    q=pairs().set_index("key",drop=False)
    r=q.loc["p48"]
    assert "57950_71590_" in r.url and r.nt==16
    ch=(ctrl.FreqMid.to_numpy()-r.fch1)/r.foff
    lo,hi=int(ch.min())-12000,int(ch.max())+12001
    print("Native channels",lo,hi,flush=True)
    s=subset(r,lo,hi)
    power=hashlib.sha256(s.astype("<f4").tobytes()).hexdigest()
    z=np.stack([robust(y) for y in s])
    dt=r.tsamp*(np.arange(len(z))+.5)
    results=[]
    for row in ctrl.itertuples():
        centre=(row.FreqMid-r.fch1)/r.foff-lo
        for sign in [1,-1,0]:
            drift=sign*float(row.DriftRates[1:-1])
            shifts=dt*drift/(r.foff*1.e6)
            grid=np.arange(100,z.shape[1]-100)
            linepower=np.sum([np.interp(grid+shift,np.arange(len(y)),y) for y,shift in zip(z,shifts)],axis=0)
            central=np.where(abs(grid-centre)<=8)[0]
            j=central[linepower[central].argmax()]
            best=robust(linepower)
            results.append(dict(key=r.key,catalog_MHz=row.FreqMid,catalog_snr=float(row.SNR[1:-1]),
                            test_drift=drift,offset_hz=(grid[j]-centre)*r.foff*1.e6,
                            score=best[j],rank=int((best>=best[j]).sum()),tested=len(best),
                            input_sha256=digest,power_sha256=power))
    result=pd.DataFrame(results)
    result.to_csv(ROOT/"convention.csv",index=False,lineterminator="\n")
    print(result.iloc[:,:8].to_string(index=False))
if __name__=="__main__":main()
