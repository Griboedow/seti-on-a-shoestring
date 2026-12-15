"""Learn the steady Stokes fraction and test a binary-label-invariant product."""
import numpy as np

MODEL = slice(0,16)
SEG = {"train":slice(16,48),"A":slice(48,80),"B":slice(80,100)}
LAGS = tuple(range(1,11))+(31,)


def box(z):
    a = np.pad(z,[(0,0)]*(z.ndim-1)+[(5,4)]).cumsum(axis=-1)
    return a[...,9:]-a[...,:-9]


def support(w,half=False):
    s = w.sum(axis=1)
    n = float(w.sum()**2/((w*w).sum() or 1.))
    largest = float(s.max()/(s.sum() or 1.))
    count = int((s>0).sum())
    return dict(cells=int(np.count_nonzero(w)),rotations=count,effective=n,largest=largest,
                enough=n>=32 if half else n>=96 and largest<=.35 and count>=8)


def phase(x):
    return np.exp(1j*np.angle(x))


class Weights:
    def __init__(self,w):
        self.w = w
        self.lags = {l:np.minimum(w[:,l:],w[:,:-l]) for l in LAGS}
        self.pair = self.lags[1]
        self.even = self.pair[:,::2]
        self.odd = self.pair[:,1::2]
        self.info = {"0":support(w),"even":support(self.even,True),"odd":support(self.odd,True)}
        self.info.update({str(l):support(v) for l,v in self.lags.items()})
        self.ok = all(v["enough"] for k,v in self.info.items() if k!="31")

    @staticmethod
    def avg(x,w):
        return np.sum(x*w)/(w.sum() or 1.)

    def unit(self,z):
        # z is a unit phasor at twice the summed residual phase.
        return self.avg(z[:,:-1]**2*z[:,1:].conj(),self.pair)

    def evaluate(self,arms,z,origin):
        angle = origin.conjugate()
        forward = (z[:,:-1]**2*z[:,1:].conj()*angle).real
        f = self.avg(forward,self.pair)
        even = self.avg(forward[:,::2],self.even)
        odd = self.avg(forward[:,1::2],self.odd)
        back = abs(self.avg(z[:,1:]**2*z[:,:-1].conj(),self.pair))
        left,right = [(self.unit(arms[:,j]**2)*angle).real for j in (0,1)]
        shared = self.avg((arms[:,0]*arms[:,1].conj()).real,self.w)
        ac = {l:float(abs(self.avg(z[:,l:]*z[:,:-l].conj(),v))) for l,v in self.lags.items()}
        peak = max(range(1,11),key=ac.get)
        base = self.ok and f>=.12 and min(even,odd)>=.06 and min(left,right)>0 and f-back>=.08 and shared>=.45
        return dict(forward=float(f),even=float(even),odd=float(odd),reverse=float(back),
                    margin=float(f-back),left=float(left),right=float(right),shared=float(shared),
                    peak=peak,short=ac[peak],lag31=ac[31] if self.info["31"]["enough"] else None,
                    before=bool(base),passed=bool(base and ac[peak]<=.20))


class Receiver:
    def __init__(self,i,blank,endpoints,channels):
        self.i = i.astype(float)
        self.sigma = np.sqrt(np.mean(abs(blank.astype(complex))**2,axis=-1,keepdims=True)/2)
        assert np.all(self.sigma>0)
        r = (self.i/self.sigma).min(axis=1)
        keep = (channels.sum(axis=-1).min(axis=1)>=20)[:,None]&(endpoints.max(axis=1)<=1)&(r>=6)
        self.raw = np.where(keep,np.minimum(1,(r/22)**2),0.)
        eligible = [(box(self.raw[s])>0).sum(axis=0)>=4 for s in (MODEL,SEG["train"])]
        self.longitudes = eligible[0]&eligible[1]
        self.w = self.raw*self.longitudes
        self.groups = {k:Weights(self.w[s]) for k,s in SEG.items()}
        self.exposure = {k:q.info for k,q in self.groups.items()}

    def fraction(self,p,s):
        w = self.raw[s,None]
        ratios = np.divide(p[s],self.i[s],out=np.zeros_like(p[s],dtype=complex),where=w>0)
        den = box(w.sum(axis=0))
        num = box((ratios*w).sum(axis=0))
        return np.divide(num,den,out=np.zeros_like(num),where=den>1e-10)

    def evaluate(self,p,centered):
        c = self.fraction(p,SEG["train"])
        h = p-self.i*c if centered else p
        r = h*phase(c).conj()/self.sigma
        arms = phase(r)
        z = phase(r.sum(axis=1))**2
        train = self.groups["train"]
        mean = train.unit(z[SEG["train"]])
        mu = phase(mean)
        seen = bool(train.ok and abs(mean)>=.10)
        values = {k:self.groups[k].evaluate(arms[s],z[s],mu) for k,s in SEG.items() if k!="train"}
        ok = {a:seen and all(v[a] for v in values.values()) for a in ("before","passed")}
        return dict(training=float(abs(mean)),mu=float(np.angle(mu)),ready=seen,**ok),values
