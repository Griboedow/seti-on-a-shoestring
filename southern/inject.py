"""Sensitivity at off-grid frequencies and geometric separation of the two predicted motions."""
from search import *
from stack import line

LEVELS=np.array([0.,.25,.5,.75,1.,1.5,2.,4.])
NREPEAT=6
NSET=8

def detuning(q,band,paths,hz):
    day=q.day.to_numpy()[::2]
    frame=paths[:,:, :,1][:,::2].reshape(2,-1)
    frame=np.vstack([frame,np.ones_like(frame[:1])])
    rows=[]
    for i,truth in enumerate(FRAMES):
        for j,test in enumerate(FRAMES+["fixed_receiver"]):
            if i==j: continue
            delta=hz*(frame[i]/frame[j]-1)
            freq=np.sort(delta)
            count=np.searchsorted(freq,freq+12.,side="right")-np.arange(len(freq))
            best=freq[count.argmax()]+6.
            aligned=abs(delta-best)<=6.0001
            rows.append(dict(band=band,truth=truth,test=test,span_hz=np.ptp(delta),n=len(delta),
                     best_offset_hz=best,within_6_hz=int(aligned.sum()),
                     dates=int(np.unique(np.repeat(day,ROWS)[aligned]).size),
                     common_grid=int(np.sum(abs(delta)<=OFFSETS.max()))))
    return rows

def process(r,h,path,k,frequencies,amplitude):
    power=read(r)
    first=(h.fch1+h.foff*r.first)*1.e6
    step=h.foff*1.e6
    grid=2.*r.anchor_hz+OFFSETS
    total=np.zeros(len(grid))
    for j,y in enumerate(power):
        model=path[k,j]
        _,scale=normalize(y)
        c=(model[1]*frequencies-first)/step
        spread=abs(model[2]-model[0])*frequencies/step
        assert np.min(np.diff(c))>250 and spread.max()<6
        ix=np.rint(c).astype(int)[:,None]+np.arange(-12,13)
        assert ix.min()>0 and ix.max()<len(y)
        area=line(ix-c[:,None],spread[:,None],.8)
        assert np.allclose(area.sum(axis=1),1.,atol=.00002)
        y[ix]+=(amplitude*scale[np.rint(c).astype(int)])[:,None]*area
        z,_=normalize(y)
        total+=filter_row(z,first,step,grid,model)
    return robust(total).astype("f4")

def assess(q,g,paths,baseline,totals,k,batch):
    band=g.band.iloc[0]
    centre=2*g.anchor_hz.iloc[0]
    rng=np.random.default_rng(2026121509+batch)
    amp=rng.permutation(np.tile(LEVELS,NREPEAT))
    offsets=(np.arange(len(amp))+.5-len(amp)/2)*4050+rng.uniform(-750.,750.,len(amp))
    assert np.min(abs(offsets))>1000
    x=baseline[:,[k]].copy()
    for i,r in enumerate(g.itertuples()):
        if i%2:continue
        h=q.iloc[i]
        assert h.key==r.key and h.target.endswith("_S")
        x[i,0]=process(r,h,paths[:,i],k,centre+offsets,amp)
    early=combine(g.iloc[:24],x[:24])[0][2,0]
    summed,visits=combine(g.iloc[24:],x[24:])
    a,b,d=summed[:,0]
    r_on,r_off,r_diff=totals[1][:,k]
    clean=totals[0][2,k]
    threshold=clean[pick(clean)[-1]]
    out=[]
    for z,o in enumerate(offsets):
        idx=np.where(abs(OFFSETS-o)<=6.)[0]
        j=idx[np.argmax(early[idx])]
        accepted=early[j]>=threshold
        pn=rank(r_on,a[j]);pf=rank(r_off,b[j]);pc=rank(r_diff,d[j])
        support=int((visits[:,2,0,j]>0).sum())
        passed=accepted and 16*max(pn,pc)<=.05 and pf>.01 and support>=4
        out.append(dict(band=band,frame=FRAMES[k],batch=batch,trial=z,amplitude=amp[z],
                injected_hz=centre+o,selected_hz=centre+OFFSETS[j],early=early[j],
                threshold=threshold,selected=accepted,late=d[j],rank_on=pn,rank_off=pf,
                rank_contrast=pc,positive_dates=support,passes=passed))
    return pd.DataFrame(out)

def main():
    loc=SCR/"injections"
    loc.mkdir(exist_ok=True)
    tag=file_hash(__file__)[:10]
    while not (ROOT/"late.json").exists():
        if "--watch" not in sys.argv or datetime.now(timezone.utc)>=datetime(2026,12,15,23,0,tzinfo=timezone.utc):
            raise SystemExit("Waiting for unmodified data")
        time.sleep(60)
    p=json.loads((ROOT/"late.json").read_text())
    assert inputs()==p["inputs"] and file_hash(ROOT/"early.csv")==p["selection"]
    q=pairs()
    masks=pd.read_csv(ROOT/"forecast.csv")
    with np.load(SCR/"paths.npz") as data:paths=data["ratio"]
    base=SCR/"processed"/p["cache"]
    tables=[]; diag=[]
    for band in [0,1]:
        g=masks[masks.band==band].reset_index(drop=True)
        assert list(g.key)==list(q.key) and len(g)==50
        baseline=np.stack([np.load(base/f"{key}_{band}.npy") for key in g.key])
        diag.extend(detuning(q,band,paths[:,band],2*g.anchor_hz.iloc[0]))
        totals=[]
        for split,ix in [("early",slice(0,24)),("late",slice(24,50))]:
            reference=combine(g.iloc[ix],baseline[ix])[0]
            with np.load(SCR/f"{split}_b{band}.npz") as f:assert np.allclose(reference,f["total"])
            totals.append(reference)
        for k,frame in enumerate(FRAMES):
            for batch in range(NSET):
                path=loc/f"{tag}_{band}_{frame}_{batch}.csv"
                if not path.exists():
                    trial=assess(q,g,paths[:,band],baseline,totals,k,batch)
                    trial.to_csv(path.with_suffix(".tmp"),index=False)
                    path.with_suffix(".tmp").replace(path)
                    print(datetime.now(timezone.utc).isoformat(timespec="seconds"),path.name,trial.passes.sum(),flush=True)
                tables.append(pd.read_csv(path))
                if "--one" in sys.argv:return
    data=pd.concat(tables,ignore_index=True)
    summary=data.groupby(["band","frame","amplitude"],as_index=False).agg(
        n=("passes","size"),selected=("selected","sum"),passed=("passes","sum"))
    assert (summary.n==NREPEAT*NSET).all()
    for name,t in [("detuning",pd.DataFrame(diag)),("injections",data),("sensitivity",summary)]:
        t.to_csv(ROOT/f"{name}.csv",index=False,lineterminator="\n")
    print(summary.pivot(index=["band","frame"],columns="amplitude",values="passed").to_string())

if __name__=="__main__":main()
