"""Rotation-invariant cross-line inner products from simultaneous dual-linear fields."""
import numpy as np

NAMES = ("instant","eight")
WIDTHS = (4,8,16,32)  # in groups of eight integrations


def polarization(z):
    x,y = z.astype(complex)
    power = abs(x)**2+abs(y)**2
    cross = 2*x*y.conj()
    q = np.stack([abs(x)**2-abs(y)**2,cross.real,cross.imag])
    return power,q/np.where(power==0,1,power)


def group(p):
    return p.reshape(*p.shape[:-1],-1,8).mean(axis=-1)


def terms(a,b):
    # For Y_1 -> Y_1 exp(i theta), the dot product is A + B cos(theta) + C sin(theta).
    return np.stack((a[0]*b[0], a[1]*b[1]+a[2]*b[2], a[2]*b[1]-a[1]*b[2]))


def pair(a,b):
    return np.stack((group(terms(a,b)),terms(group(a),group(b))))


def compact(data):
    x,y = [data[k].astype(complex) for k in ("1665","1667")]
    i,a = polarization(x.transpose(1,0,2))
    j,b = polarization(y.transpose(1,0,2))
    powers = np.stack((i.mean(axis=-1),j.mean(axis=-1)))
    u,v = a[:,0],b[:,0]
    gain = []
    for mult in (.7,1.3):
        m = x[0].copy()
        m[1] *= mult
        r = pair(polarization(m)[1],v)
        gain.append(r[:,0]+r[:,1])
    # A common phase alternates by a half turn every integration on selected groups.
    pattern = np.where(np.arange(u.shape[1])%2,1,-1)
    f = np.stack([np.ones(len(pattern)),pattern,pattern])
    alt = pair(f*u,f*v)
    return dict(terms=pair(a,b),powers=powers,means=np.stack((u.mean(axis=1),v.mean(axis=1))),
                gain=np.stack(gain),alternating=alt[:,0]+alt[:,1],
                example=np.stack([x[0,:,:512],y[0,:,:512]]))


def series(data,band=0,angle=0.):
    t = data["terms"][:, :, band]
    return t[:,0]+np.cos(angle)*t[:,1]+np.sin(angle)*t[:,2]


def corr(x,y):
    a,b = x-x.mean(),y-y.mean()
    return float((a@b)/max(np.linalg.norm(a)*np.linalg.norm(b),1.e-14))


def cells(y,w,o):
    n = (len(y)-o)//w
    return y[o:o+n*w].reshape(n,2,w//2).mean(axis=-1).T


def stats(y,w,o):
    u,v = cells(y,w,o)
    same,different = corr(u,v),corr(v[:-1],u[1:])
    diff = same-different
    return dict(width=w,origin=o,symbols=len(u),inside=same,across=different,edge=diff,
                score=float(diff*np.sqrt(len(u))))


def fit(y):
    bias,scale = float(np.mean(y)),float(np.std(y))
    z = (y-bias)/scale
    choice = max((stats(z,w,o) for w in WIDTHS for o in range(w)),key=lambda r:r["score"])
    return dict(**choice,bias=bias,scale=scale)


def measure(y,m,advance):
    w = m["width"]
    o = (m["origin"]-advance)%w
    z = (y-m["bias"])/m["scale"]
    t = stats(z,w,o)
    u,v = cells(z,w,o)
    x = (u+v)*.5
    repeat = max(abs(corr(x[:-k],x[k:])) for k in range(1,9))
    return dict(**t,positive=float(np.mean(x>0)),repeat=repeat),x


def classify(r):
    return (r["symbols"]>=64 and min(r["power1"],r["power2"])>=2 and r["inside"]>=.20
            and r["edge"]>=.18 and .2<=r["positive"]<=.8 and r["repeat"]<.35
            and r["edge"]>max(abs(r[k]) for k in ("low","high","off")) and r["exceed"]<=1)


def nulls(x,models,advance,seed):
    spectrum = np.fft.rfft(x,axis=1)
    rng = np.random.default_rng(seed)
    out = []
    for i in range(199):
        f = np.exp(2j*np.pi*rng.random(spectrum.shape[1]))
        f[0] = 1.
        if x.shape[1]%2==0:
            f[-1] = rng.choice([-1.,1.])
        y = np.fft.irfft(spectrum*f,n=x.shape[1],axis=1)
        vals = [stats(v,m["width"],(m["origin"]-advance)%m["width"])["edge"]
                for v,m in zip(y,models)]
        out.append(dict(draw=i,instant=vals[0],eight=vals[1],maximum=max(vals)))
    return out


def evaluate(x,data,off,models,advance,seed=None):
    null = [] if seed is None else nulls(x,models,advance,seed)
    powers = data["powers"]
    ratios = powers[:,0]/powers[:,1:].mean(axis=1)
    back = [series(data,1),series(data,2),series(off)]
    out = []
    for j,m in enumerate(models):
        r,_ = measure(x[j],m,advance)
        a,b,c = [stats(v[j],r["width"],r["origin"])["edge"] for v in back]
        r.update(receiver=NAMES[j],power1=ratios[0],power2=ratios[1],low=a,high=b,off=c,
                 exceed=sum(q["maximum"]>=r["edge"] for q in null))
        out.append(dict(**r,passed=bool(classify(r))))
    return out,null
