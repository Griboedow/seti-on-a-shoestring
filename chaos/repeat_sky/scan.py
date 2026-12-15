"""A two-channel period scan and exact transfer tests on later stretches."""
import sys
import numpy as np
import pandas as pd

from phases import HERE, TARGETS, AMPLITUDES, plan, record, bits
sys.path.insert(0,str(HERE.parent/"repeat_link"))
from lag import values,lag_list,reorder,TOL
sys.path.pop(0)


def save(name,df,create=False):
    f = HERE/(name+".csv")
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=1.e-10,rtol=1.e-10)
    return df


def permuted(z,ids,nlags):
    return np.concatenate([values(z[ix].transpose(0,2,1))[:,:,:nlags].min(axis=1)
                           for ix in np.array_split(ids,5)])


def at_lag(z,ids,p):
    # Only the selected later lag is needed. No wraparound.
    n = len(z)-p
    def batch(ix):
        scores = []
        for j in (0,1):
            v = z[:,j][ix]
            x,y = v[:,:n],v[:,p:]
            a,b = x.sum(axis=1,dtype=float),y.sum(axis=1,dtype=float)
            d = np.sqrt(a*(n-a)*b*(n-b))
            both = (x*y).sum(axis=1,dtype=float)
            scores.append(np.divide(np.sqrt(n)*(n*both-a*b),d,
                                    out=np.zeros_like(d),where=d>0))
        return np.minimum(*scores)
    return np.concatenate([batch(ix) for ix in np.array_split(ids,4)])


def prepare(i,rows,lags):
    tables,visits = [],[]
    for j,(s,x,controls) in enumerate(rows):
        ids = reorder(len(x),[32631,i,j])
        null = []
        for k,r in enumerate(controls):
            z = bits(r,i)
            v = values(z.T)[:,:len(lags)].min(axis=0)
            q = permuted(z,ids,len(lags))
            ranks = (1+(q>=v-TOL).sum(axis=0))/1000
            null.append(ranks)
            tables.extend(dict(target=TARGETS[i],stage=s,control=k,lag=p,score=a,rank=b)
                          for p,a,b in zip(lags,v,ranks,strict=True))
        visits.append((s,x,ids,np.stack(null)))
    return visits,tables


def inspect(i,visits,lags,signals):
    selected = None
    tested = []
    bad = []
    for (s,x,ids,background),z in zip(visits,signals,strict=True):
        separate = values(z.T)[:,:len(lags)]
        v = separate.min(axis=0)
        best = int(np.flatnonzero(v>=v.max()-TOL)[0])
        if selected is None:
            selected = best
            ref = permuted(z,ids,len(lags)).max(axis=1)
        else:
            ref = at_lag(z,ids,int(lags[selected]))
        p = lags[selected]
        rank = (1+np.sum(ref>=v[selected]-TOL))/1000
        corr = separate[:,selected]/np.sqrt(len(x)-p)
        bad.append(background[:,selected]<=.01)
        tested.append(dict(target=TARGETS[i],stage=s,n=len(x),lag=p,best=lags[best],
                           first=z[:,0].sum(),second=z[:,1].sum(),pairs=len(x)-p,
                           r1=corr[0],r2=corr[1],score=v[selected],rank=rank,
                           best_score=v[best],lowest_control=background[:,selected].min(),
                           passed=rank<=.01 and min(corr)>=.1))
    first = all(r["passed"] for r in tested)
    veto = (np.sum(bad,axis=0)>=2).any()
    return tested,dict(target=TARGETS[i],lag=lags[selected],before_veto=first,
                       veto=bool(veto),passed=first and not veto)


def repeated(i,trial,visits,lags):
    rng = np.random.default_rng([31561,i,trial])
    word = rng.choice([-1,1],size=50)
    shifts = rng.integers(50,size=len(visits))
    glyphs = [word[(np.arange(len(x))+s)%50,None] for s,(_,x,_,_) in zip(shifts,visits,strict=True)]
    iid = [rng.choice([-1,1],size=(len(x),1)) for _,x,_,_ in visits]
    for k,label in enumerate(["weak","strong","independent"]):
        amp = AMPLITUDES[i][min(1,k)]
        delta = glyphs if k<2 else iid
        z = [bits(row[1],i,amp*u) for row,u in zip(visits,delta,strict=True)]
        tests,res = inspect(i,visits,lags,z)
        exact = bool(res["passed"] and res["lag"]==50) if k<2 else False
        yield dict(**res,trial=trial,kind=label,amplitude=amp,exact=exact,
                   **{r["stage"]+"_rank":r["rank"] for r in tests})


def run(i,create=False,raw=False,full=True):
    plan()
    name = TARGETS[i]
    rows = record(i,create and not (HERE/"linear.npz").exists(),raw)
    lags = lag_list(min(len(x) for _,x,_ in rows))
    assert 50 in lags
    visits,tables = prepare(i,rows,lags)
    save(name+"_controls",pd.DataFrame(tables),create)
    actual,decision = inspect(i,visits,lags,[bits(x,i) for s,x,_ in rows])
    observations = save(name+"_sky",pd.DataFrame(actual),create)
    if full:
        sim = [r for t in range(12) for r in repeated(i,t,visits,lags)]
        save(name+"_trials",pd.DataFrame(sim),create)
    df = pd.read_csv(HERE/(name+"_trials.csv"))
    weak,strong = [int(df[df.kind==k].exact.sum()) for k in ("weak","strong")]
    neg = int(df[df.kind=="independent"].passed.sum())
    summary = dict(**decision,weak=weak,strong=strong,controls=neg,
                   sensitive=strong>=10 and neg<=1)
    save(name+"_summary",pd.DataFrame([summary]),create)
    print(observations[["target","stage","n","lag","best","r1","r2","rank","passed"]].round(4)
          .to_string(index=False),flush=True)
    print(summary,flush=True)


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    for i,name in enumerate(TARGETS):
        if "--all" in sys.argv or name in sys.argv:
            run(i,"--create" in sys.argv,"--raw" in sys.argv)
