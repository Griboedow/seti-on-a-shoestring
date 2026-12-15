"""Cross-line polarization switching. Train on one interval and propagate sample phase."""
import numpy as np

WIDTHS = (8,16,32,64)
N = 8072
FS = 2929687.5/1024


def stokes(y):
    x,z = y.astype(np.complex128)
    i = abs(x)**2+abs(z)**2
    cross = x*z.conj()
    q = np.stack((abs(x)**2-abs(z)**2, 2*cross.real, 2*cross.imag),axis=1)
    p = q/np.where(i>0,i,1)[:,None]
    return i,p


def halves(x,w,o):
    n = (len(x)-o)//w
    return x[o:o+n*w].reshape(n,2,w//2,-1).mean(axis=2)


def center(x):
    mu = x.mean(axis=(0,1))
    u = x-mu
    scale = np.sqrt(np.mean(np.sum(u*u, axis=2)))
    return u, mu, max(scale,1.e-14)


def matrix(a,b):
    # Compare equal-duration pairs with equal lag in both time orders.
    x,y = a[:,0],a[:,1]
    u,v = b[:,0],b[:,1]
    return (x.T@v+y.T@u)/(2*len(x))-(y[:-1].T@u[1:]+x[1:].T@v[:-1])/(2*(len(x)-1))


def contrast(p,w,o):
    a,m,s = center(halves(p[0],w,o))
    b,n,t = center(halves(p[1],w,o))
    return matrix(a,b)/(s*t), (m,n), (a,b)


def train(p):
    best = None
    for w in WIDTHS:
        for o in range(w):
            z,means,_ = contrast(p,w,o)
            u,s,v = np.linalg.svd(z,full_matrices=False)
            if best is None or s[0] > best["score"]:
                axes = np.stack((u[:,0],v[0]))
                if axes[0,np.argmax(abs(axes[0]))] < 0:
                    axes *= -1
                best = dict(w=w, origin=o, score=float(s[0]), axes=axes.tolist(),
                            offsets=np.sum(axes*means,axis=1).tolist())
    return best


def origin(model, advance):
    return (model["origin"]-advance)%model["w"]


def edge(p,model,advance):
    z,_,_ = contrast(p,model["w"],origin(model,advance))
    return float(model["axes"][0]@z@model["axes"][1])


def corr(x,y):
    a,b = x-x.mean(),y-y.mean()
    return float(np.sum(a*b)/max(np.linalg.norm(a)*np.linalg.norm(b),1e-14))


def metrics(i,p,model,advance):
    w,o = model["w"],origin(model,advance)
    z,means,(a,b) = contrast(p,w,o)
    left,right = np.array(model["axes"])
    x = (a.mean(axis=1)+means[0])@left-model["offsets"][0]
    y = (b.mean(axis=1)+means[1])@right-model["offsets"][1]
    d = [halves(v,w,o).mean(axis=(1,2)) for v in i]
    return dict(w=w,origin=o,symbols=len(x),edge=float(left@z@right),
                rho=corr(x,y),intensity=corr(*d),positive1=float(np.mean(x>0)),
                positive2=float(np.mean(y>0)),agreement=float(np.mean((x>0)==(y>0))))


def passes(r):
    return (r["edge"]>=.08 and r["rho"]>=.25 and abs(r["intensity"])<r["rho"]
            and .2<=r["positive1"]<=.8 and .2<=r["positive2"]<=.8
            and min(r["power1"],r["power2"])>=2 and r["edge"]>r["control"]
            and r["exceed"]<=1)


def channels(data, band):
    one,two = [stokes(data[k][band]) for k in ("1665","1667")]
    return (one[0],two[0]), (one[1],two[1])


def controls(data, model, advance):
    return [edge(channels(data,b)[1],model,advance) for b in (1,2)]


def powers(data):
    v = [np.mean(np.sum(abs(data[k].astype(complex))**2,axis=1),axis=1)
         for k in ("1665","1667")]
    return {f"power{j+1}":float(x[0]/np.mean(x[1:])) for j,x in enumerate(v)}


def test(data,off,model,advance,seed):
    i,p = channels(data,0)
    out = metrics(i,p,model,advance)
    null = []
    if seed is not None:
        w = model["w"]
        rng = np.random.default_rng(seed)
        for k in rng.choice(np.arange(2*w+1,len(i[0])-2*w),size=199,replace=False):
            val = edge((p[0],np.roll(p[1],k,axis=0)),model,advance)
            null.append(dict(shift=int(k),edge=val))
    exceeds = sum(r["edge"] >= out["edge"] for r in null)
    low,high = controls(data,model,advance)
    comp = edge(channels(off,0)[1],model,advance)
    out.update(**powers(data),guard1=low,guard2=high,other=comp,
               control=max(abs(low),abs(high),abs(comp)),exceed=exceeds)
    for k in range(2):
        weighted = np.average(p[k],axis=0,weights=i[k])
        out[f"polarized{k+1}"] = float(np.linalg.norm(weighted))
    return {**out,"passed":passes(out)},null
