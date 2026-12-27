"""Test fixed W3 phase predictions before opening the combined flags."""
from archive import np,pd,ID,read,save,locked
from measure import groups,solution,estimate


def separate(g,key):
    return g[g.outside] if key=="outside" else g


def gap(a,b):
    return abs((a-b+.5)%1-.5)


def unit(x):
    return np.array([np.cos(2*np.pi*x),np.sin(2*np.pi*x)])


def count_trials(meta,a,b,fa,fb,k):
    # The physical first clock and the eclipse control are injected separately.
    phi=np.arange(32)/32
    templates=[np.cos(2*np.pi*(g.phase.to_numpy()[:,None]*k-phi)) for g in (a,b)]
    out=[]
    for label,add3,add2 in [("none",0,0),("nominal",.11,.06),("reverse",.11,-.06),
                            ("double",.22,.12),("reverse_double",.22,-.12)]:
        values=[]
        for g,sol,template,delta in zip((a,b),(fa,fb),templates,(add3,add2)):
            y=g.f.to_numpy()[:,None]
            f=y+delta*template*np.average(g.f,weights=g.error.to_numpy()**-2)
            values.append(estimate(sol,f)[k])
        left,right=values
        good3=left["ok"]&(left["snr"]>=3)&(left["amplitude"]>=.05)
        good2=right["ok"]&(right["snr"]>=3)&(right["amplitude"]>=.03)
        aligned=gap(left["peak"],right["peak"])<=.10
        positive=np.min(np.sum(left["unit"][:,None,:]*right["slopes"],axis=0),axis=0)>0
        out.append(dict(**meta,trial=label,count=len(phi),detected3=good3.sum(),
                        detected2=good2.sum(),passed=(good3&good2&aligned&positive).sum()))
    return out


def run():
    locked("forecast.sha256")
    a,b=[read(s+"_fits.csv.gz") for s in ["train","test"]]
    keys=[ID,"stratum","isolated","subset","k"]
    fits=a.merge(b,on=keys,suffixes=("_3","_2"),validate="1:1")
    fits["both"]=fits.supported_3&fits.supported_2
    fits["eligible"]=fits.strong_3&fits.supported_2
    fits["gap"]=gap(fits.peak_3,fits.peak_2)
    fits["phase_pass"]=fits.strong_3&fits.strong_2&(fits.gap<=.10)
    fits["min_projection"]=np.nan
    train,test=[groups(read(x+"_scans.csv.gz")) for x in ["train","test"]]
    rng=np.random.default_rng(1817)
    offsets={i:rng.random(4096) for i in a.source_id.unique()}
    trials=[]
    shifts={(s,m,k):np.zeros(4096,dtype=int) for s in ("W3","W2","field")
            for m in ("full","outside") for k in (1,2)}
    for row in fits[fits.both].itertuples():
        i,m,k=row.source_id,row.subset,row.k
        g,h=separate(train[i],m),separate(test[i],m)
        fa,fb=solution(g),solution(h)
        values=estimate(fb,h.f.to_numpy()[:,None])[k]
        slopes=values["slopes"][:,:,0]
        proj=unit(row.peak_3)@slopes
        fits.loc[row.Index,"min_projection"]=proj.min()/row.level_2
        if row.strong_3 and row.strong_2:
            phase=row.peak_3+k*offsets[i]
            accept=(gap(phase,row.peak_2)<=.10)&((unit(phase).T@slopes).min(axis=1)>0)
            shifts[row.stratum,m,k]+=accept
        meta=dict(source_id=i,stratum=row.stratum,subset=m,k=k)
        trials.extend(count_trials(meta,g,h,fa,fb,k))
    fits["repeat"]=fits.phase_pass&(fits.min_projection>0)
    outside=fits[fits.subset=="outside"].set_index([ID,"k"]).repeat
    fits["survives"]=fits.repeat & (fits.subset=="full") & fits.isolated & np.array([
        outside.loc[(i,k)] for i,k in zip(fits.source_id,fits.k)])
    save(fits,"predictions.csv.gz")
    save(pd.DataFrame(trials),"trials.csv.gz")
    results=[]
    for key,counts in shifts.items():
        s,m,k=key
        d=fits[(fits.stratum==s)&(fits.subset==m)&(fits.k==k)]
        n=d.repeat.sum()
        results.append(dict(stratum=s,subset=m,k=k,targets=len(d),train=d.supported_3.sum(),
                            strong=d.strong_3.sum(),both=d.both.sum(),eligible=d.eligible.sum(),
                            phase=d.phase_pass.sum(),repeats=n,survives=d.survives.sum(),
                            shifted_mean=counts.mean(),shifted99=np.quantile(counts,.99),
                            shifted_ge=(counts>=n).sum(),draws=len(counts)))
    save(pd.DataFrame(results),"scores.csv")
    print(pd.DataFrame(results).to_string(index=False))
    power=pd.DataFrame(trials).groupby(["stratum","subset","k","trial"],as_index=False)[
        ["count","detected3","detected2","passed"]].sum()
    save(power,"injections.csv")
    print(power[(power.stratum=="W3")&(power.subset=="full")].to_string(index=False))


if __name__=="__main__":
    run()
