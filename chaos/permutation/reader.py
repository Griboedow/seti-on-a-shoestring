"""Score only within-side orderings that pivot bits alone do not determine."""
import numpy as np
import pandas as pd

from ordering import I,J,POW,RULES,CODES,SECTIONS,blocks,shuffles,replay,source,save


def score(x,rule):
    # Input trial x block x slot x station. Swap station for the target ordering.
    offsets = x[:,:,:7]-x[:,:,7:8]
    high = offsets>0
    code = np.sum(high*POW[None,None,:,None],axis=2)
    truth = np.sign(x[:,:,I,::-1]-x[:,:,J,::-1]).astype(np.int8)
    allowed = ((high[:,:,I]==high[:,:,J]) & (offsets[:,:,I]!=0) & (offsets[:,:,J]!=0))
    order = CODES[rule].astype(np.int8)
    predicted = np.sign(order[:,I]-order[:,J])[code].swapaxes(2,3)
    counts = allowed.sum(axis=(1,2))
    hits2 = counts + (allowed*predicted*truth).sum(axis=(1,2))
    frac = hits2/(2*np.maximum(counts,1))
    minority = high.sum(axis=(1,2))
    minority = np.minimum(minority,7*x.shape[1]-minority)
    return frac,counts,hits2,minority


def pair(x,rule,controls):
    orig,n,k,m = score(x[None,...],rule)
    low = float(orig.min())
    ok = n.min()>=500 and m.min()*4>=7*len(x) and low>=.75
    if controls:
        y = np.take_along_axis(x[None,...],shuffles(len(x))[...,None],axis=2)
        ranks = score(y,rule)[0].min(axis=1)
        rank = float((1+(ranks>=low).sum())/200)
    else:
        rank = np.nan
    return dict(blocks=len(x),p_n=n[0,0],f_n=n[0,1],p_hits2=k[0,0],f_hits2=k[0,1],
                p_min=m[0,0],f_min=m[0,1],parkes=orig[0,0],fast=orig[0,1],low=low,
                rank=rank,threshold=bool(ok),passed=bool(ok and rank<=.01))


def inspect(x,rule,sky=False):
    a = [dict(phase=p,**pair(blocks(x,0,p),rule,False)) for p in range(8)]
    phase = max(a,key=lambda r:r["low"])["phase"]
    tests = []
    for j in (1,2):
        sample = blocks(x,j,phase)
        # A failed threshold cannot change the final decision. Still compute every sky rank.
        init = pair(sample,rule,False)
        if sky or init["threshold"]:
            init = pair(sample,rule,True)
        tests.append(dict(section=SECTIONS[j],phase=phase,**init))
    return a,tests


def sky_tables(x,create=False):
    cal,test = [],[]
    for rule in RULES:
        a,z = inspect(x,rule,True)
        cal.extend(dict(rule=rule,**r) for r in a)
        test.extend(dict(rule=rule,**r) for r in z)
    save("clock",pd.DataFrame(cal),create)
    return save("sky",pd.DataFrame(test),create)


def simulations(x,create=False):
    rows = []
    for i in range(32):
        for family,y in replay(x,i):
            for rule in RULES:
                _,z = inspect(y,rule)
                b,c = z
                exact = b["phase"]==0
                hit = b["passed"] and c["passed"]
                rows.append(dict(placement=i,family=family,rule=rule,phase=b["phase"],
                    exact=exact,low_b=b["low"],low_c=c["low"],rank_b=b["rank"],rank_c=c["rank"],
                    threshold=b["threshold"] and c["threshold"],both=hit,recovered=exact and hit))
    df = save("trials",pd.DataFrame(rows),create)
    z = df.groupby(["family","rule"],sort=False,as_index=False).agg(
        trials=("placement","size"),exact=("exact","sum"),threshold=("threshold","sum"),
        both=("both","sum"),recovered=("recovered","sum"))
    return save("sensitivity",z,create)


if __name__=="__main__":
    data = source()
    print(sky_tables(data,True).to_string(index=False),flush=True)
    print(simulations(data,True).to_string(index=False))
