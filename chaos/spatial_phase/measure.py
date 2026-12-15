"""Order detection with no transmitted labels and a separate demo identity test."""
import sys
import numpy as np
import pandas as pd

from source import HERE, SAMPLE, MODES, STATIONS, AZIMUTHS, pin

ORDERS = np.arange(1,17,dtype=int)
NAMES = ("A","B","C","D")


def unit(x):
    return x/abs(x)


def scores(z):
    x = unit(z)[:,None]**ORDERS
    # Fixed tie tolerance also handles the exact deterministic cycle.
    means = np.stack([r.mean(axis=0) for r in np.split(x,[400,600,800])])
    peak = abs(means).max(axis=1,keepdims=True)
    winners = np.argmax(abs(means)>=peak-1.e-12,axis=1)
    ref = np.exp(-1j*np.angle(means[0]))
    projection = (means*ref).real
    i = winners[0]
    stable = np.all(winners==i) and projection[1:,i].min()>=.30
    summary = dict(order=i+1,repeat=bool(stable),eight=bool(stable and i==7),
                   retained=projection[1:,i].min(),eight_min=projection[1:,7].min(),
                   **{n+"_order":j+1 for n,j in zip(NAMES,winners)})
    return summary,means,projection


def align(z,ref):
    x = unit(z)
    def best(s):
        r = np.correlate(unit(s),x[:400],mode="valid")[:len(s)-999].conj()/400
        idx = np.argmax(abs(r))
        return abs(r[idx]),idx,r[idx]
    searches = [best(v) for v in (ref,ref.conj())]
    flip = int(searches[1][0]>searches[0][0])
    strength,offset,v = searches[flip]
    prototype = unit((ref.conj() if flip else ref)[offset:offset+1000])
    matched = (x*prototype.conj()*np.exp(-1j*np.angle(v))).real
    assert abs(matched[:400].mean()-strength)<1.e-12
    later = matched[400:].reshape(3,200).mean(axis=1)
    return dict(conjugate=bool(flip),offset=offset,angle=np.angle(v),initial=strength,
                B=later[0],C=later[1],D=later[2],matched=later.min()>=.7)


def scenarios(z,idx):
    rng = np.random.default_rng([31547,*idx])
    for trial in range(48):
        angle = rng.uniform(-np.pi,np.pi,len(z))
        yield "rotate",trial,z*np.exp(1j*angle)
        yield "shuffle",trial,rng.permutation(z)
    yield "cycle",0,abs(z)*np.exp(1j*np.pi/4*(np.arange(len(z))%8))


def save(name,t,create=False):
    df = pd.DataFrame(t)
    f = HERE/(name+".csv")
    if create and not f.exists():
        df.to_csv(f,index=False,float_format="%.13g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(f),check_dtype=False,
                                  check_exact=False,atol=2.e-10,rtol=2.e-10)
    return df


def collect(symbols,flags,reference,create=False):
    results,profiles,checks,controls,errors = [],[],[],[],[]
    for g,m,a in np.ndindex(2,2,3):
        z = symbols[g,m,a]
        label = dict(setup=g+1,mode=MODES[m],deg=STATIONS[a])
        stats,v,s = scores(z)
        results.append(dict(**label,**stats))
        for j,k in enumerate(ORDERS):
            profiles.append(dict(**label,order=k,**{n+"_real":x for n,x in zip(NAMES,s[:,j])},
                                 **{n+"_abs":abs(x) for n,x in zip(NAMES,v[:,j])}))
        checks.append(dict(**label,**align(z,reference)))
        for kind,trial,x in scenarios(z,[g,m,a]):
            stats = scores(x)[0]
            controls.append(dict(**label,kind=kind,trial=trial,**stats))
    for g,m,a in np.ndindex(2,2,5):
        e = flags[g,m,a]
        bins = e.reshape(10,300).sum(axis=1)
        errors.append(dict(setup=g+1,mode=MODES[m],deg=AZIMUTHS[a],n=len(e),
                           errors=int(e.sum()),rate=e.mean(),
                           **{f"block{k+1}":int(v) for k,v in enumerate(bins)}))
    res = save("measured",results,create)
    save("orders",profiles,create)
    aud = save("alignment",checks,create)
    ctl = save("controls",controls,create)
    err = save("errors",errors,create)
    return res,aud,ctl,err


def assess(res,err):
    decisions = []
    for setup in (1,2):
        a = res[res.setup==setup].pivot(index="deg",columns="mode",values="eight")
        v = err[err.setup==setup].pivot(index="deg",columns="mode",values="rate")
        side = a.loc[[20,40]]
        delta = (v.mixed-v.fixed).drop(0)
        decisions.append(dict(setup=setup,on=bool(a.loc[0].all()),lost=int((side.fixed&~side.mixed).sum()),
                              added=int((side.mixed&~side.fixed).sum()),mixed=int(side.mixed.sum()),
                              error_contrast=v.loc[0,"mixed"]<.05 and (delta>=.10).sum()>=3))
    return pd.DataFrame(decisions)


def plan(create=False):
    pin("plan",["protocol.md","source.py","retrieve.py","measure.py"],create)


def lock(create=False):
    pin("results_lock",["plan.json","measured.csv","orders.csv","alignment.csv","controls.csv",
                        "errors.csv","decision.csv"],create)


def run(create=False):
    plan()
    with np.load(SAMPLE,allow_pickle=False) as f:
        res,aud,ctl,err = collect(f["symbols"],f["flags"],f["reference"],create)
    dec = save("decision",assess(res,err),create)
    lock(create)
    print(res.round(4).to_string(index=False))
    print(err.pivot(index=["setup","deg"],columns="mode",values="rate").round(4))
    print(aud.round(4).to_string(index=False))
    print(ctl.groupby("kind")[["repeat","eight"]].sum())
    print(dec.to_string(index=False))


if __name__=="__main__":
    if "--lock" in sys.argv:
        plan(True)
    else:
        run("--create" in sys.argv)
