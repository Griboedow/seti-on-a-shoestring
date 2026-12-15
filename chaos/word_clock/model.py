"""All alignment hypotheses on the same six-frame windows."""
import numpy as np
from scipy.stats import rankdata

WIN = np.lib.stride_tricks.sliding_window_view
PHASE = np.arange(6)
ODD = (-1.)**np.arange(5)
I,J = np.triu_indices(5)


def schedules():
    out = []
    for r in PHASE:
        t = r+PHASE
        for a,b in [(0,0),(0,1),(1,0),(1,1)]:
            out.append(2*PHASE+((t+np.where(t<6,a,b))%2))
    return np.array(out)


def train(x):
    y = WIN(x,12)
    z = np.log(y[np.isfinite(y).all(axis=1)])
    assert len(z)>=256
    # Covariance of adjacent log increments, with zero stationary mean.
    mats = []
    for idx in schedules():
        u = np.diff(z[:,idx],axis=-1)
        c = u.T@u/len(z)
        c += .01*np.trace(c)/5*np.eye(5)
        mats.append(c)
    m = np.stack(mats)
    assert np.linalg.slogdet(m)[0].min()>0
    coef = np.linalg.inv(m)[:,I,J]*(1+(I!=J))
    return coef.T.copy(),-.5*np.linalg.slogdet(m)[1]


def angular(z,fit):
    coef,offset = fit
    u = z/np.linalg.norm(z,axis=1)[:,None]
    q = (u[:,I]*u[:,J])@coef
    assert np.all(q>0)
    w = np.exp(offset-2.5*np.log(q))
    return np.log(w.reshape(-1,6,4).mean(axis=-1))


def qscore(z):
    return ((z@ODD)**2-(z*z).sum(axis=-1))/2


def chunks(y,fit):
    x = y[:360*(len(y)//360)].reshape(-1,360)
    inc = np.diff(np.log(x),axis=-1)
    z = WIN(inc,5,axis=-1)
    use = np.isfinite(z).all(axis=-1)&(z!=0).any(axis=-1)
    k,start = np.nonzero(use)
    ix = k*6+start%6
    def sums(u=None):
        return np.bincount(ix,weights=u,minlength=6*len(x)).reshape(-1,6)
    count = sums()
    ok = count.min(axis=1)>=20
    # The rank comparator includes every finite edge, within the same chunk.
    ranks = rankdata(abs(inc),axis=1,nan_policy="omit")
    u = (ranks-.5)/np.maximum(1,np.isfinite(inc).sum(axis=-1))[:,None]-.5
    qq = qscore(WIN(u,5,axis=-1)[use])
    q = sums(qq)[ok]/count[ok]
    score = angular(z[use],fit)
    # Relative position r=(start-p) mod 6, for clock phase p.
    assigned = np.take_along_axis(score,(start[:,None]-PHASE)%6,axis=1)
    a = np.zeros_like(count,dtype=float)
    for i in PHASE:
        a[:,i] = np.bincount(k,weights=assigned[:,i],minlength=len(x))
    a = a[ok]/count[ok].sum(axis=1,keepdims=True)
    v = np.stack([a,q])
    return v-v.mean(axis=2,keepdims=True),ok,int(count[ok].sum())


def rank_test(y,models,seed):
    pairs = [chunks(x,f) for x,f in zip(y,models,strict=True)]
    assert np.array_equal(pairs[0][1],pairs[1][1])
    v = np.stack([z[0] for z in pairs]).reshape(4,-1,6)
    n = v.shape[1]
    assert n>0
    offsets = np.random.default_rng(seed).integers(6,size=(999,n))
    # Circular shifts by row. One shared draw for both methods and fluxes.
    mat = np.eye(6)[offsets].reshape(999,-1)
    rolled = np.stack([mat@np.roll(v,-i,axis=-1).reshape(4,-1).T/n for i in PHASE],axis=1)
    return v.mean(axis=1),rolled.transpose(2,0,1),n,pairs[0][2]


def analyze(months,models,seed):
    rows = []
    for j,s in enumerate("ABC"):
        z,sim,n,total = rank_test(months[s],models,[*seed,j])
        if j==0:
            anchor = z[:2].argmax(axis=1)
        for h in range(4):
            i = h%2
            chosen = int(anchor[i])
            best = int(z[h].argmax())
            maximum = sim[h].max(axis=1)
            pmax = (1+np.sum(maximum>=z[h,best]))/1000
            rank = (1+np.sum((maximum if j==0 else sim[h,:,chosen])>=z[h,chosen]))/1000
            margin = z[h,best]-np.partition(z[h],-2)[-2]
            rows.append(dict(month=s,flux=["sap","pdc"][h//2],method=["angular","rank"][i],
                             chunks=n,windows=total,anchor=chosen,peak=best,margin=margin,
                             rank=rank,pmax=pmax,passed=n>=10 and chosen==best and rank<=.01,
                             **{f"phase{p}":a for p,a in enumerate(z[h])}))
    return rows
