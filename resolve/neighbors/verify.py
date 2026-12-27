"""Recompute ranks, selection counts and explicit raw-count injections."""
from extract import HERE, TARGET, np, pd, chosen, load, schedule, trends
import sys


def offline():
    data=pd.read_csv(HERE/"placements.csv.gz")
    info=pd.read_csv(HERE/"stars.csv").set_index("epic")
    g=pd.read_csv(HERE/"geometry.csv").set_index("epic")
    results=pd.read_csv(HERE/"results.csv").set_index("test")
    assert len(g)==408 and g.channel.eq(42).all()
    assert len(data)==513*27 and (data.power>.5).all()
    bright=set(g[g.kp.between(8.5,10.5)&~g.prior].index)-{TARGET}
    assert len(bright)==22
    flat={i for i in bright if info.flat[i]>.8}
    assert len(flat)==14
    assert len(set(map(int,info.rows[249673195].split()))|
               set(map(int,info.rows[249645244].split())))==17
    for name,row in results.iterrows():
        if name=="physical":
            ids=[249645244,249673195]
            kind="physical"
        elif name=="published_neighbor":
            ids=[249704360]
            kind="physical"
        else:
            label,kind=name.split("_")
            ids={"bright":sorted(bright),"flat":sorted(flat),"target":[TARGET]}[label]
            if kind=="total":
                kind="all"
        stack=data.pivot(index="shift",columns="epic",values=kind)[ids].to_numpy()
        med=np.median(stack,axis=1)
        np.testing.assert_allclose(med[0],row.estimate,atol=1.e-9)
        assert np.sum(med>=med[0])==row.upper and np.sum(med<=med[0])==row.lower
        # A median stays positive on each deletion iff the smallest deletion
        # median (after dropping one largest contributor) stays positive.
        worst=np.sort(stack,axis=1)[:,:-1] if len(ids)>1 else stack
        for keys,add in [("null",0),("half",.5),("unit",1),("reverse",-1)]:
            rank=1+len(med[1:])-np.searchsorted(np.sort(med[1:]),med[1:]+add,side="left")
            ok=(rank<=.01*len(med))&((stack[1:]>-add).mean(axis=1)>.5)
            ok&=np.median(worst[1:],axis=1)>-add
            assert np.sum(ok)==row[keys],(name,keys)
    print("All 11 comparisons and 44 recovery counts verified")


def from_raw():
    data=pd.read_csv(HERE/"placements.csv.gz")
    target=load(TARGET)
    t,shifts,H=schedule(target)
    nominal=H[:,0]
    meta=pd.read_csv(HERE/"stars.csv").set_index("epic")
    tx=meta.counts[TARGET]/12
    for i in chosen():
        d=target if i==TARGET else load(i)
        keep=d["good"]
        x=trends(t,d["x"],d["y"])[keep]
        f=d["raw"][keep]
        c=int(meta.column[i]-min(d["col"]))
        samples=[0,71,200,511]
        z=H[keep][:,samples]
        # Independent residualization by direct least squares on the templates.
        u=z-x@np.linalg.lstsq(x,z,rcond=None)[0]
        original=data[data.epic==i].set_index("shift").loc[shifts[samples]]
        for k in ("physical","all","column"):
            if k=="physical":
                if original.physical.isna().all():
                    continue
                j=550-min(d["col"])
                flux=f[:,:,j][:,d["mask"][:,j]]
                scale=tx*flux.shape[1]
            elif k=="all":
                flux=f[:,d["mask"]]
                scale=meta.counts[i]
            else:
                flux=f[:,:,c][:,d["mask"][:,c]]
                scale=meta.counts[i]
            y=flux.sum(axis=1)
            y=y-x@np.linalg.lstsq(x,y,rcond=None)[0]
            direct=-(u.T@y)/np.sum(u*u,axis=0)/scale
            np.testing.assert_allclose(direct,original[k],atol=1.e-6)
            # Add the known signal in raw count units before summing the pixels.
            h=nominal[keep]
            raw=(flux-h[:,None]*scale/flux.shape[1]).sum(axis=1)
            b=np.linalg.lstsq(np.c_[x,h],raw,rcond=None)[0][-1]
            assert abs(-b/scale-direct[0]-1)<2e-6
    print("Explicit raw count injections and four direct placements checked on all 27 stamps")


if __name__=="__main__":
    offline()
    if "--raw" in sys.argv:
        from_raw()
