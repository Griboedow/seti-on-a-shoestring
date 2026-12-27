"""Audit support, nuisance projection, deletion ranges and matched totals."""
from data import HERE,LIGHT,load,NAMES,study,np,pd
from scipy.spatial.distance import cdist

d,X,H=load()
g=pd.read_csv(HERE/"coverage.csv")
drops=pd.read_csv(HERE/"deletions.csv",dtype={"events":str}).fillna({"events":""})
cadences=pd.read_csv(HERE/"cadences.csv")
event_table=pd.read_csv(HERE/"events.csv")
prev=pd.read_csv(LIGHT/"scores.csv").iloc[0]


def check(a,b):
    np.testing.assert_allclose(a,b,rtol=0.,atol=2.e-6)


# Brute-force nearest-neighbor distances, no tree.
xy=d[["x","y"]].to_numpy()
ix=d["index"].to_numpy()
for k in range(8):
    test=d.fold.to_numpy()==k
    outside=(ix<ix[test].min()-49)|(ix>ix[test].max()+49)
    train=outside & d.quiet.to_numpy()
    dist=cdist(xy[test],xy[train],metric="seuclidean",V=np.var(xy[train],axis=0)).min(axis=1)
    check(dist,d.distance[test])

for name in ["all","supported"]:
    good=(np.ones(len(d),bool) if name=="all" else d.supported.to_numpy())
    tab=drops[drops["mask"]==name]
    assert len(tab)==407
    for side in ["early","late"]:
        m=good&((d.fold.to_numpy()<4)==(side=="early"))
        selected=np.where(H[m].any(axis=0))[0]
        groups=np.zeros((len(d),len(selected)+len(NAMES)))
        lever=np.zeros(len(d))
        for fold in np.unique(d.fold[m]):
            use=m&(d.fold.to_numpy()==fold)
            q=study.projection(X[use])
            # Use explicit projection matrices and the regression deletion identity.
            r=np.eye(use.sum())-q@q.T
            lever[use]=r.diagonal()
            groups[use]=r@np.c_[H[use][:,selected],d.loc[use,list(NAMES)].to_numpy()]
        b=groups[:, :len(selected)]
        u=groups[:,len(selected):]
        assert len(selected)==14
        chosen=event_table[(event_table["mask"]==name)&(event_table.half==side)]
        check(np.linalg.lstsq(b,u,rcond=None)[0],chosen[list(NAMES)].to_numpy())
        memo={}
        for r in tab.itertuples():
            deleted=tuple(x for x in str(r.events).split("+") if x and int(x)-1 in selected)
            if deleted not in memo:
                free=np.isin(selected,[int(x)-1 for x in deleted])
                design=np.c_[b[:,~free].sum(axis=1),b[:,free]]
                memo[deleted]=np.linalg.lstsq(design,u,rcond=None)[0][0]
            check(memo[deleted],[getattr(r,f"{side}_{k}") for k in NAMES])
        t=b.sum(axis=1)
        for drop in cadences[(cadences["mask"]==name)&(cadences.half==side)].itertuples():
            i,=np.where(ix==drop.index)[0]
            assert lever[i]>1.e-6
            scale=(t@u-t[i]*u[i]/lever[i])/(t@t-t[i]**2/lever[i])
            check(scale,[getattr(drop,k) for k in NAMES])
        if name=="all":
            check(memo[()][0],prev[side])
            check(memo[()][2],prev["A_"+side])
        print(name,side,"events",len(selected),"cadence deletions",sum(m&(d.template>0)))
print("All 814 event-deletion rows and single-cadence comparisons verified.")
