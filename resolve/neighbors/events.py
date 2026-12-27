"""One box at a time, keeping the other 27 as nuisance terms at their true times."""
import warnings
from extract import HERE, TARGET, np, pd, load, schedule, trends, qr
from scipy.sparse import csr_matrix


def grid(t,dt):
    r=pd.read_csv(HERE.parents[1]/"smear/events.csv")
    X=[]
    for e in r.itertuples():
        u=np.abs(t-e.bkjd)
        a=e.duration_hours/48
        overlap=np.clip(np.minimum(2*a,a+dt/2-u)/dt,0,1)
        X.append(e.depth_ppm*1.e-6*overlap)
    return np.column_stack(X)


def basis(a):
    q,r,_=qr(a,pivoting=True,mode="economic")
    return q[:,abs(r.diagonal())>abs(r[0,0])*1.e-11]


def shifted(z):
    n=len(z)
    i=np.repeat(np.arange(n),np.count_nonzero(z))
    j=(i+np.tile(np.flatnonzero(z),n))%n
    vals=np.tile(z[z>0],n)
    return csr_matrix((vals,(i,j)),shape=(n,n))


def recover(d,t,H,templates,mode,meta,stress=None):
    k=d["epic"]
    good=d["good"]
    counts=meta.counts[k]
    if mode=="target":
        loss=-d["raw"][good].sum(axis=(1,2))/counts
    else:
        j=(550 if mode=="physical" else meta.column[k])-d["col"][0]
        if mode=="physical":
            counts=meta.counts[TARGET]/12*d["mask"][:,j].sum()
        loss=-d["raw"][good,:,j].sum(axis=1)/counts
    first=basis(trends(t,d["x"],d["y"])[good])
    R=H[good]-first@(first.T@H[good])
    y=loss-first@(first.T@loss)
    b=R.T@y
    if stress is None:
        stress=np.argsort(b)[-3:]
    pooled=[]
    for omit in [[],*[[j] for j in range(28)],stress]:
        u=R.sum(axis=1)
        if len(omit):
            A=R[:,omit]
            u-=A@np.linalg.lstsq(A,u,rcond=None)[0]
        pooled.append((u@y)/(u@u))
    scores=[]
    for j,T in enumerate(templates):
        # At each shift project out the same columns, including the other boxes.
        rest=basis(np.delete(R,j,axis=1))
        v=y-rest@(rest.T@y)
        block=T[:,good]
        pow0=np.asarray(block.power(2).sum(axis=1)).ravel()
        norm=pow0-((block@first)**2).sum(axis=1)-((block@rest)**2).sum(axis=1)
        full=H[:,j]@H[:,j]
        use=(pow0>=.5*full)&(norm>=.3*full)
        score=np.full(len(H),np.nan)
        score[use]=(block@v)[use]/norm[use]
        scores.append(score)
    return np.array(scores),np.array(pooled),stress,b


def main():
    meta=pd.read_csv(HERE/"stars.csv").set_index("epic")
    g=pd.read_csv(HERE/"geometry.csv").set_index("epic")
    target=load(TARGET)
    t,_,P=schedule(target)
    H=grid(t,target["dt"])
    np.testing.assert_allclose(H.sum(axis=1),P[:,0],atol=1.e-13)
    templates=[shifted(z) for z in H.T]
    bright=sorted(set(g[g.kp.between(8.5,10.5)&~g.prior].index)-{TARGET})
    sets={"target":[TARGET],"physical":[249645244,249673195],"bright":bright}
    stress=None
    tables=[]
    results=[]
    for name,ids in sets.items():
        scores=[]
        pooled=[]
        for epic in ids:
            d=target if epic==TARGET else load(epic)
            vals,leave,stress,b=recover(d,t,H,templates,name,meta,stress)
            if name=="target":
                frac=b/b.sum()
                target_scale=vals[:,0]
            print(name,epic,len(vals),flush=True)
            scores.append(vals)
            pooled.append(leave)
        scores=np.array(scores)
        count=np.isfinite(scores).sum(axis=0)
        if name=="target":
            omissions=pd.DataFrame({"omit":["none",*map(str,range(1,29)),",".join(map(str,sorted(stress+1)))]})
        omissions[name]=np.median(pooled,axis=0)
        if name=="target":
            continue
        with warnings.catch_warnings():
            warnings.filterwarnings("ignore",message="All-NaN slice encountered")
            med=np.nanmedian(scores,axis=0)
        med[count<(8 if name=="bright" else 2)]=np.nan
        tables.append(pd.DataFrame(med.T,columns=[name+str(i) for i in range(1,29)]))
        for j,row in enumerate(med):
            null=np.sort(row[1:][np.isfinite(row[1:])])
            k=int(.05*(len(null)+1)/56)
            lo=null[k-1] if k>=2 else np.nan
            upper=row[0]-lo
            power=np.mean(null-lo<1) if k>=2 else np.nan
            missed=np.mean(null+1-lo<1) if k>=2 else np.nan
            use=np.isfinite(upper) and power>=.8 and missed<=.01
            results.append(dict(model=name,event=j+1,contributors=count[j,0],
                 target=target_scale[j],numerator_share=frac[j],measured=row[0],
                 shifts=len(null),k=k,lower_noise=lo,upper=upper,power=power,
                 unit_miss=missed,supported=use,below_unit=use and upper<1))
    pd.concat(tables,axis=1).to_csv(HERE/"event_samples.csv.gz",index_label="shift",
        float_format="%.8g",compression={"method":"gzip","mtime":0})
    omissions.to_csv(HERE/"omissions.csv",index=False,float_format="%.10g")
    pd.DataFrame(results).to_csv(HERE/"events.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    main()
