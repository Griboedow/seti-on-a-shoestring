"""Post-screen specificity audit for a 336 microsecond polarization lag."""
import sys
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.signal import correlate

from phases import HERE, bits, record, pin, plan, TARGETS
from scan import inspect, prepare, lag_list, save, TOL

P = 21
HALF = 44
I = TARGETS.index("NRT")


def locks(create=False):
    plan()
    parts = ("sky","summary","trials","controls")
    pin("results_lock",["plan.json","linear.npz"]+[k+"_"+s+".csv" for k in TARGETS for s in parts])
    pin("followup_plan",["results_lock.json","followup.md"])
    pin("fold_model",["followup_plan.json","fold.py"],create)


def curve(z):
    p = np.arange(1,216)
    n = len(z)-p
    ans = []
    for t in z.T.astype(float):
        joint = np.rint(correlate(t,t,method="fft")[len(t)-1+p])
        c = t.cumsum()
        a,b = c[n-1], c[-1]-c[p-1]
        denom = np.sqrt(a*(n-a)*b*(n-b))
        ans.append(np.divide(joint*n-a*b,denom,out=np.zeros(len(p)),where=denom>0))
    return np.stack(ans,axis=1)


def similarity(a,b):
    x = a-a.mean(axis=-2,keepdims=True)
    y = b[...,::-1]-b.mean(axis=-2,keepdims=True)[...,::-1]
    d = (x*x).sum(axis=-2)*(y*y).sum(axis=-2)
    v = (x*y).sum(axis=-2)
    return np.divide(v,np.sqrt(d),out=np.zeros_like(v),where=d>0)


def shifts(k):
    rng = np.random.default_rng([55713,k])
    offset = rng.integers(P,size=(999,HALF,1))
    return np.arange(HALF)[:,None]*P+(np.arange(P)+offset)%P


def check(z,ids):
    r = curve(z)
    multiples = np.arange(1,11)*P-1
    neighbors = r[multiples[:,None]+np.r_[-5:0,1:6]]
    contrast = (r[multiples]-neighbors.mean(axis=1)).mean(axis=0)
    u = z[:2*HALF*P].reshape(2,HALF,P,2)
    x,y = u.mean(axis=1)
    rho = similarity(x,y)
    null = similarity(x,u[1].reshape(-1,2)[ids].mean(axis=1))
    rank = (1+np.sum(null.min(axis=1)>=rho.min()-TOL))/1000
    return dict(above=(r[15:128].min(axis=1)>=.1).sum(),at20=r[19].min(),at21=r[20].min(),
                at22=r[21].min(),contrast1=contrast[0],contrast2=contrast[1],
                transfer1=rho[0],transfer2=rho[1],rank=rank,
                comb=contrast.min()>=.05,fold=rho.min()>=.5 and rank<=.01)


def replays(rows,ids,blank):
    lags = lag_list(len(rows[0][1]))
    visits,_ = prepare(I,rows,lags)
    for t in range(24):
        rng = np.random.default_rng([70191,t])
        word = rng.choice([-1,1],P)
        repeats,iid,slow = [],[],[]
        for s,x,v in rows:
            n = len(x)
            repeats.append(word[(np.arange(n)+rng.integers(P))%P])
            iid.append(rng.choice([-1,1],size=n))
            y = gaussian_filter1d(rng.standard_normal(n),sigma=80)
            slow.append((y-y.mean())/y.std())
        for label,amp,change in [("repeat",3,repeats),("repeat",15,repeats),
                                  ("independent",15,iid),("smooth",15,slow)]:
            v = [bits(r[1],I,amp*d[:,None]) for d,r in zip(change,rows,strict=True)]
            _,old = inspect(I,visits,lags,v)
            checks = [check(z,a) for z,a in zip(v,ids,strict=True)]
            comb = all(k["comb"] for k in checks)
            fold = all(k["fold"] for k in checks)
            yield dict(trial=t,kind=label,amplitude=amp,lag=old["lag"],original=old["passed"],
                       at21=old["passed"] and old["lag"]==P,comb=comb,fold=fold,
                       both=comb and fold and not blank)


def run(create=False,full=False):
    locks(create)
    rows = record(I)
    ids = [shifts(k) for k in range(len(rows))]
    test = []
    for (s,x,b),ix in zip(rows,ids,strict=True):
        for label,r in [("sky",x),("blank",b[0])]:
            test.append(dict(stage=s,window=label,**check(bits(r,I),ix)))
    table = save("folded",pd.DataFrame(test),create)
    blank = any(r["comb"] and r["fold"] for r in test if r["window"]=="blank")
    print(table.round(4).to_string(index=False),flush=True)
    if full:
        save("counterexamples",pd.DataFrame(replays(rows,ids,blank)),create)
    trials = pd.read_csv(HERE/"counterexamples.csv")
    assert len(trials.drop_duplicates(["kind","amplitude","trial"]))==len(trials)==96
    groups = trials.groupby(["kind","amplitude"])[["original","at21","comb","fold","both"]].sum()
    print(groups.to_string())
    pin("fold_lock",["fold_model.json","folded.csv","counterexamples.csv"],create)


if __name__=="__main__":
    run("--create" in sys.argv,True)
