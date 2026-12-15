"""Evaluate five frozen orbits by direct filtering in the held-out scans."""
from search import *

def frozen():
    lock=json.loads((ROOT/"lock.json").read_text())
    assert inputs()==lock["inputs"] and sha(ROOT/"predictions.csv")==lock["predictions"]
    prior=pd.read_csv(ROOT/"predictions.csv")
    assert len(prior)==5
    pars=parameters()[prior.orbit]
    assert np.allclose(pars,prior[["speed_ms","anchor1_s","anchor2_s"]].values,rtol=1.e-12,atol=1.e-8)
    return prior,pars

def forecast(prior,pars):
    records=[]
    for i,r in TABLE.iterrows():
        dt=times(r)
        ratio=predict(pars,dt)
        f=ratio*prior.frequency_hz.to_numpy()[:,None,None]
        for j,h in enumerate(prior.itertuples()):
            records.append(dict(choice=h.choice,orbit=h.orbit,frequency_hz=h.frequency_hz,
                 key=r.key,source=r.source,split=r.split,first_hz=f[j,0,0],last_hz=f[j,-1,-1],
                 drift_hz_s=(f[j,-1,-1]-f[j,0,0])/(r.nt*r.tsamp),
                 mean_sweep_hz=abs(f[j,:,2]-f[j,:,0]).mean()))
    pd.DataFrame(records).to_csv(ROOT/"expected.csv",index=False,float_format="%.16g",lineterminator="\n")

def rank(x,j):
    return int(np.sum(x>=x[j]-1.e-8))/len(x)

def score(split,prior,pars):
    rows=[];details=[];cube=[];halves=[];grids=[]
    for i,r in TABLE[TABLE.split==split].iterrows():
        path=predict(pars,times(r))
        y,first,channel=prefilter(r)
        values=direct(y,first,channel,path)
        combined=standard(values.sum(axis=1,dtype=float))
        pieces=np.stack([standard(x.sum(axis=1,dtype=float)) for x in np.array_split(values,2,axis=1)])
        cube.append(combined)
        halves.append(pieces)
        for k,h in enumerate(prior.itertuples()):
            j=h.grid_index
            rows.append(dict(choice=h.choice,orbit=h.orbit,frequency_hz=h.frequency_hz,
                 key=r.key,source=r.source,score=combined[k,j],first_half=pieces[0,k,j],
                 second_half=pieces[1,k,j],upper_fraction=rank(combined[k],j),
                 positive=int(np.sum(values[k,:,j]>0))))
            for ti,u in enumerate(path[k]):
                details.append(dict(choice=h.choice,orbit=h.orbit,key=r.key,source=r.source,row=ti,
                       frequency_hz=u[1]*h.frequency_hz,response=values[k,ti,j]))
    arr=np.stack(cube)
    assert np.isfinite(arr).all()
    results=[]
    if split!="june":
        on,off,d,z=statistic(arr[::2].sum(axis=0),arr[1::2].sum(axis=0),len(arr)//2)
    for k,h in enumerate(prior.itertuples()):
        j=h.grid_index
        base=dict(choice=h.choice,orbit=h.orbit,frequency_hz=h.frequency_hz)
        if split=="june":
            a=arr[-1,k]
            b=arr[:-1,k,j]
            v=rank(a,j)
            u,w=halves[-1][:,k,j]
            results.append(dict(**base,target=a[j],max_reference=b.max(),rank_target=v,
                       first_half=u,second_half=w,passes=bool(v<=.05 and a[j]>b.max() and min(u,w)>0)))
        else:
            a,b,c=on[k],off[k],d[k]
            pn=rank(a,j);pf=rank(b,j);pc=rank(c,j)
            ok=5*max(pn,pc)<=.05 and pf>.01
            positive=int((arr[::2,k,j]-arr[1::2,k,j]>0).sum())
            results.append(dict(**base,target=a[j],reference=b[j],contrast=c[j],score=z[k,j],
                positive_pairs=positive,rank_target=pn,rank_reference=pf,rank_contrast=pc,
                adjusted_5=min(1.,5*max(pn,pc)) if split=="third" else None,
                passes=bool(ok and positive>=6) if split=="third" else None))
        indices=np.where(abs(GRID-GRID[j])<=1400)[0]
        for l in indices:
            if split=="june":
                grids.append(dict(**base,delta_hz=GRID[l]-GRID[j],target=a[l],max_reference=arr[:-1,k,l].max()))
            else:
                grids.append(dict(**base,delta_hz=GRID[l]-GRID[j],target=a[l],reference=b[l],contrast=c[l]))
    for suffix,data in [("_scans",rows),("_integrations",details),("_scores",results),("_profiles",grids)]:
        pd.DataFrame(data).to_csv(ROOT/(split+suffix+".csv"),index=False,float_format="%.15g",lineterminator="\n")
    np.save(SCR/(split+"_cube.npy"),arr)
    print(split,pd.DataFrame(results).round(5).to_string(index=False),flush=True)

if __name__=="__main__":
    prior,pars=frozen()
    if "--forecast" in sys.argv:forecast(prior,pars)
    else:score(sys.argv[1],prior,pars)
