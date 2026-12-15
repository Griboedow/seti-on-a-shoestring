"""Train a single Doppler template per object, with all validation spectral pixels kept closed."""
import warnings
from dataclasses import dataclass
from spectra_data import *
from predict_rvs import variants

WAVE=846.+np.arange(961)*.025
USE=(WAVE>=846.75)&(WAVE<=869.25)
BAND=WAVE[USE]
A_GAMMA=-1.9308486
C=299792.458


def clean(obs):
    flux,err=obs["flux"][USE],obs["error"][USE]
    valid=np.isfinite(flux)&np.isfinite(err)&(err>0)
    if obs["ccd"]<1 or valid.sum()<700:
        return
    q=np.linalg.qr(np.column_stack([np.ones(valid.sum()),BAND[valid]-858.]),mode="reduced")[0]
    v=flux[valid]
    raw=v-q@(q.T@v)
    noise=1.4826*np.median(abs(raw-np.median(raw)))
    if not np.isfinite(noise) or noise<=0:
        return
    return valid,q,noise,raw


def standard(exclude=None):
    labels=observations("HD202410A","train")+observations("HD202410A","valid")
    values=[np.where(np.isfinite(o["error"])&(o["error"]>0),o["flux"],np.nan)
            for o in labels if o["transit_id"]!=exclude and clean(o) is not None]
    with warnings.catch_warnings():
        warnings.simplefilter("ignore",RuntimeWarning)
        mean=np.nanmedian(np.array(values),axis=0)
    ok=np.isfinite(mean)
    return np.interp(WAVE,WAVE[ok],mean[ok])


@dataclass
class Visit:
    meta: dict
    mask: np.ndarray
    q: np.ndarray
    noise: float
    raw: np.ndarray
    template: np.ndarray

    def shifted(self,v):
        # Both wavelength grids are barycentric. Positive velocity is redward.
        w=BAND[self.mask]*(1+A_GAMMA/C)/(1+np.asarray(v)[...,None]/C)
        model=np.interp(w,WAVE,self.template)
        return (model-(model@self.q)@self.q.T)/self.noise

    def standardized(self):
        return np.clip(self.raw/self.noise,-7.,7.)

    def moments(self,v):
        model=self.shifted(v)
        return model@self.standardized(),np.sum(model**2,axis=-1)


class Batch:
    def __init__(self,code,part,unlock=False):
        self.code=code
        self.part=part
        shared=standard()
        use=[]
        for obs in observations(code,part,unlock):
            data=clean(obs)
            if data is None:
                continue
            template=standard(obs["transit_id"]) if code=="HD202410A" else shared
            use.append(Visit(obs,*data,template))
        self.obs=use
        self.n=len(use)
        self.t=np.array([num(s.meta,"bjd_tcb")-2455197.5-7.5*365.25 for s in use])
        self.group=np.unique([int(v.meta["group"]) for v in use],return_inverse=True)[1]
        self.ng=len(set(self.group))
        self.systemic=num(rows(code,part)[0],"gamma_catalogue")
        ids=[s.meta["transit_id"] for s in use]
        self.wave={}
        for name,signal in variants(code,self.t):
            data={a["transit_id"]:num(a,"dv_plus") for a in load("rvs_forecasts.csv")
                  if a["code"]==code and a["mode"]==name}
            exact=np.array([data[i] for i in ids])
            assert np.allclose(exact,signal,atol=2e-6)
            self.wave[name]=exact

    def profile(self,V):
        assert V.shape[-1]==self.n
        dots,norms=[],[]
        for j,o in enumerate(self.obs):
            a,b=o.moments(V[...,j])
            dots.append(a)
            norms.append(b)
        return np.asarray(dots),np.asarray(norms)

    def velocities(self):
        models=[("static",0,np.zeros(self.n))]
        for name,x in self.wave.items():
            models.extend((name,s,s*x) for s in (1,-1))
        g=self.systemic+np.arange(-30,31.)
        choices=[(name,s,gm) for name,s,_ in models for gm in g]
        v=np.vstack([g[:,None]+dv for _,_,dv in models])
        return choices,v

    def train(self):
        assert self.part=="train"
        if self.code in NEW:
            assert self.n>=10 and self.ng>=5
        choices,V=self.velocities()
        dots,norms=self.profile(V)
        result=pick(choices,dots.sum(axis=0),norms.sum(axis=0))
        result=dict(code=self.code,n=self.n,groups=self.ng,median_noise=np.median([s.noise for s in self.obs]),**result)
        return result


def pick(choices,dot,norm):
    a=np.clip(dot/norm,0.,3.)
    gain=2*a*dot-a*a*norm
    sta=np.argmax(gain[:61])
    mov=61+np.argmax(gain[61:])
    mode,sign,gamma=choices[mov]
    return dict(mode=mode,sign=sign,gamma=gamma,contrast=a[mov],gain=gain[mov],
                gamma_static=choices[sta][2],contrast_static=a[sta],gain_static=gain[sta],
                difference=gain[mov]-gain[sta])


def freeze(result):
    code=result["code"]
    ahead=[]
    for r in load("rvs_forecasts.csv"):
        if r["code"]!=code or r["mode"]!=result["mode"] or r["part"]!="valid":
            continue
        dv=num(r,"dv_plus")*result["sign"]
        ahead.append(dict(code=code,transit_id=r["transit_id"],bjd_tcb=r["bjd_tcb"],group=r["group"],
                          mode=r["mode"],sign=result["sign"],dv=dv,v=result["gamma"]+dv,
                          contrast=result["contrast"],v_static=result["gamma_static"],
                          contrast_static=result["contrast_static"]))
    return ahead


def main():
    report,shifts=[],[]
    for code in CONTROLS+NEW:
        result=Batch(code,"train").train()
        print(result,flush=True)
        report.append(result)
        shifts.extend(freeze(result))
    save("rvs_training.csv",report)
    save("rvs_frozen.csv",shifts)


if __name__=="__main__":
    main()
