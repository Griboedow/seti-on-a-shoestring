"""Exhaustive search over a common family of orbital trajectories and frequencies."""
from surfaces import *

def inputs():
    return {f:sha(ROOT/f) for f in ["archive.py","motions.py","surfaces.py","search.py",
        "protocol.md","forecast.csv","bounds.csv","fit_files.csv","../bank/basis.py","../eight/stack.py",
        "../velocities/core.py","../velocities/model.py","../velocities/fit.json","../eight/headers.csv"]}

def statistic(a,b,count):
    on=a/np.sqrt(count)
    off=b/np.sqrt(count)
    contrast=(on-off)/np.sqrt(2.)
    return on,off,contrast,np.minimum(on,contrast)

def search_block(indices,q,planes):
    sums=np.zeros((2,len(indices),len(GRID)),dtype="f4")
    for i,plane in planes.items():
        scores=estimate(q[:,i],i,plane)
        sums[i%2]+=scores
    return statistic(sums[0],sums[1],len(planes)//2)

def run(start=0,stop=None,batch=64):
    active=inputs()
    root=SCR/"fit"/hashlib.sha256(json.dumps(active,sort_keys=True).encode()).hexdigest()[:10]
    root.mkdir(exist_ok=True,parents=True)
    data=tracks()
    params=parameters()
    sel=TABLE.index[TABLE.split=="fit"]
    assert len(sel)==32 and np.all(sel%6<4)
    planes={i:surface(i) for i in sel}
    stop=len(params) if stop is None else stop
    best=np.full((4,len(GRID)),-np.inf)
    who=np.zeros(len(GRID),dtype=int)
    cols=np.arange(len(GRID))
    for j in range(start,stop,batch):
        ids=np.arange(j,min(j+batch,stop))
        path=root/f"{j:06d}_{ids[-1]:06d}.npz"
        if not path.exists():
            a,b,d,z=search_block(ids,data[ids],planes)
            iy=z.argmax(axis=0)
            peaks=np.stack([m[iy,cols] for m in (a,b,d,z)])
            owner=ids[iy]
            with path.with_suffix(".tmp").open("wb") as s:np.savez(s,peaks=peaks,owner=owner)
            path.with_suffix(".tmp").replace(path)
        else:
            with np.load(path) as f:
                peaks=f["peaks"];owner=f["owner"]
        use=peaks[-1]>best[-1]
        best[:,use]=peaks[:,use]
        who[use]=owner[use]
        if j%(batch*10)==0:print(utc().isoformat(timespec="seconds"),j,stop,flush=True)
    if start==0 and stop==len(params):freeze(best,who,active)

def freeze(best,who,active):
    assert np.isfinite(best).all() and inputs()==active
    grid=pd.DataFrame(dict(grid_index=np.arange(len(GRID)),frequency_hz=GRID,orbit=who,
                 target=best[0],reference=best[1],contrast=best[2],score=best[3]))
    order=np.argsort(-best[3],kind="stable")
    chosen=[]
    for j in order:
        if all(abs(GRID[j]-GRID[k])>=5000. for k in chosen):chosen.append(j)
        if len(chosen)==5:break
    table=grid.iloc[chosen].copy()
    table.insert(0,"choice",np.arange(1,6))
    pars=parameters()[table.orbit]
    for i,col in enumerate(("speed_ms","anchor1_s","anchor2_s")):table[col]=pars[:,i]
    grid.to_csv(ROOT/"maxima.csv",index=False,float_format="%.13g",lineterminator="\n")
    table.to_csv(ROOT/"predictions.csv",index=False,float_format="%.16g",lineterminator="\n")
    (ROOT/"lock.json").write_text(json.dumps(dict(inputs=active,predictions=sha(ROOT/"predictions.csv"),
          templates=len(parameters()),frequencies=len(GRID),exposures=32*16),indent=2))
    print(table.round(4).to_string(index=False),flush=True)

def calibration(i):
    # An interpolation audit, using no candidate selection.
    which=np.array([0,31,15123,35558,59288])
    pars=parameters()[which]
    row=TABLE.iloc[i]
    plane=surface(i)
    approx=estimate(tracks()[which,i],i,plane)
    raw,first,channel=prefilter(row)
    path=predict(pars,times(row))
    values=direct(raw,first,channel,path)
    exact=standard(values.sum(axis=1,dtype=float))
    for j,idx in enumerate(which):
        err=exact[j]-approx[j]
        yield dict(key=row.key,orbit=idx,rms=np.sqrt(np.mean(err**2)),max_abs=np.max(abs(err)),
                   correlation=np.corrcoef(exact[j],approx[j])[0,1])

if __name__=="__main__":
    if "--check" in sys.argv:
        rows=[r for i in (0,1,2) for r in calibration(i)]
        frame=pd.DataFrame(rows)
        print(frame.agg({"rms":"max","max_abs":"max","correlation":"min"}))
        frame.to_csv(ROOT/"interpolation.csv",index=False,lineterminator="\n")
    else:run()
