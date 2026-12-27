"""Per-event leverage on the two frozen halves, with no residual clipping."""
from itertools import combinations
from data import HERE,EVENTS,NAMES,load,np,pd,study


def stats(q):
    return dict(zip(NAMES,q))


def gram(h,y,x):
    proj=study.projection(x)
    data=np.c_[h,y]
    residual=data-proj@(proj.T@data)
    return residual[:,:h.shape[1]].T@residual


class Half:
    """Within-fold projected normal equations for boxes and four observables."""
    def __init__(self,d,X,H,mask):
        self.ids=np.flatnonzero(H[mask].any(axis=0))
        self.rows=np.flatnonzero(mask)
        self.h=H[mask][:,self.ids]
        self.y=d.loc[mask,list(NAMES)].to_numpy()
        self.x=X[mask]
        self.fold=d.fold.to_numpy()[mask]
        self.parts={k:self.part(k) for k in np.unique(self.fold)}
        self.sums=sum(self.parts.values())
        self.g=self.sums[:,:len(self.ids)]
        self.b=self.sums[:,len(self.ids):]
        assert np.linalg.matrix_rank(self.g)==len(self.ids)
        self.joint=np.linalg.solve(self.g,self.b)
        self.energy=self.g.sum()
        self.pooled=self.b.sum(axis=0)/self.energy

    def part(self,k,drop=None):
        use=self.fold==k
        if drop is not None:
            use[drop]=False
        return gram(self.h[use],self.y[use],self.x[use])

    def restrict(self,remove):
        # Fit an individual nuisance coefficient for each excluded box.
        omit=np.isin(self.ids,remove)
        a=(~omit).astype(float)
        if not a.any():
            return np.full(len(NAMES),np.nan)
        if omit.any():
            a[omit]=-np.linalg.solve(self.g[omit][:,omit],self.g[omit]@a)
        return a@self.b/(a@self.g@a)

    def cadence(self,row):
        k=self.fold[row]
        m=self.sums-self.parts[k]+self.part(k,row)
        return m[:,len(self.ids):].sum(axis=0)/m[:,:len(self.ids)].sum()


def solve(d,X,H,name,valid,tables):
    halves=[Half(d,X,H,valid&(d.fold.to_numpy()//4==s)) for s in [0,1]]
    for s,h in enumerate(halves):
        key=dict(mask=name,half=["early","late"][s])
        support=h.h>0
        for i,event in enumerate(h.ids):
            rows=h.rows[support[:,i]]
            listing=EVENTS.iloc[event].to_dict()
            listing["event"]=int(event+1)
            tables["events"].append(dict(**key,**listing,samples=len(rows),
                unsupported=(~d.supported.iloc[rows]).sum(),weight=h.g[i].sum()/h.energy,
                contribution=h.b[i,0]/h.energy,**stats(h.joint[i])))
        for i in np.flatnonzero(support.any(axis=1)):
            r=d.iloc[h.rows[i]]
            tables["cadences"].append(dict(**key,index=r["index"],cadence=r.cadence,
                event="+".join(map(str,h.ids[support[i]]+1)),time=r.time,
                depth_ppm=1.e6*r.template,distance=r.distance,limit=r.limit,
                supported=r.supported,**stats(h.cadence(i))))
        categories={"all":np.ones(len(EVENTS),bool),"short":EVENTS.duration_hours<=2,
                    "long":EVENTS.duration_hours>2,"shallow":EVENTS.depth_ppm<=220,
                    "deep":EVENTS.depth_ppm>220}
        for label,group in categories.items():
            n=len(np.intersect1d(h.ids,np.flatnonzero(group)))
            if n:
                q=h.restrict(np.flatnonzero(~group))
                tables["groups"].append(dict(**key,group=label,n=n,**stats(q)))
        for label,func in [("mean",np.mean),("median",np.median)]:
            tables["groups"].append(dict(**key,group=label,n=len(h.ids),
                **stats(func(h.joint,axis=0))))
        tables["coverage"].append(dict(**key,rows=len(h.rows),events=len(h.ids),
            samples=support.any(axis=1).sum(),energy=h.energy,**stats(h.pooled)))
    for n in [0,1,2]:
        for omit in combinations(np.union1d(*[h.ids for h in halves]),n):
            early,late=[h.restrict(omit) for h in halves]
            row=dict(mask=name,n=n,events="+".join(str(j+1) for j in omit))
            for side,q in [("early",early),("late",late)]:
                row.update({side+"_"+k:v for k,v in stats(q).items()})
            row["contrast"]=early[0]-late[0]
            tables["deletions"].append(row)


if __name__=="__main__":
    d,X,H=load()
    tables={key:[] for key in ["coverage","events","groups","cadences","deletions"]}
    solve(d,X,H,"all",np.ones(len(d),bool),tables)
    solve(d,X,H,"supported",d.supported.to_numpy(),tables)
    for key,rows in tables.items():
        out=pd.DataFrame(rows)
        if key=="coverage":
            print(out.to_string(index=False))
        out.to_csv(HERE/(key+".csv"),index=False,float_format="%.11g")
