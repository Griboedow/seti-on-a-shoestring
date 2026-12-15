"""Visit-level DR4 astrometry, a circular-orbit search and a grouped-phase validation."""
from dataclasses import dataclass
from service import *
from retrieve_epochs import path, A, B, BH

REF=7.5*365.25  # J2017.5 relative to J2010.0, TCB
NPHASE=19999
THRESH=.05/62


@dataclass
class Curve:
    t: np.ndarray
    x: np.ndarray
    y: np.ndarray
    g: np.ndarray
    agis: np.ndarray
    tid: np.ndarray
    ambiguous: int
    original: int


def curve(sid,agis_only=False,mean=False):
    with np.load(path(sid)) as z:
        select=lambda field:z[field][:,1:].copy()
        tid=z["transit_id"]
        clock=((tid>>17)&0x000003FFFFFFFFFF)*.0002048
        ambiguous=((np.abs(clock[:,None]-clock[None,:])<1.) &
                   (((tid[:,None]^tid[None,:])&0x1f000)==0)).sum(axis=1)>1
        sec=select("obs_time_tcb")
        t=(sec+z["obs_time_bary_corr"][:,None])*1.e-9/86400.-REF
        a=np.deg2rad(select("scan_pos_angle"))
        pf=z["parallax_factor_al"][:,None]+np.zeros_like(a)
        y=select("centroid_pos_al")
        err=select("centroid_pos_error_al")
        agis=select("used_by_agis_al")==1
        v=(abs(y)<20000)&(err>0)&(err<5)&(sec>0)&np.isfinite(t+a+pf)
        if agis_only:
            v &= agis
        kept=np.where((v.sum(axis=1)>=5)&~ambiguous)[0]
        kept=kept[np.argsort(clock[kept])]
        u,w=np.sin(a),np.cos(a)
        X=np.stack([u,w,u*t/365.25,w*t/365.25,pf,np.sin(3*a),np.cos(3*a)],axis=2)
        X,y,t,v,agis,midt=(q[kept] for q in (X,y,t,v,agis,tid))
    weight=v/v.sum(axis=1)[:,None]
    avg=lambda b:(weight*np.where(v,b,0.)).sum(axis=1)
    x=np.einsum("ij,ijk->ik",weight,np.where(v[:,:,None],X,0.))
    b=np.linalg.lstsq(x[:,:5],avg(y),rcond=None)[0]
    ym=avg(y) if mean else x[:,:5]@b+np.nanmedian(np.where(v,y-X[:,:,:5]@b,np.nan),axis=1)
    tm=avg(t)
    g=np.cumsum(np.r_[False,np.diff(tm)>1.]) if len(tm) else np.array([],int)
    return Curve(tm,x,ym,g,avg(agis),midt,int(ambiguous.sum()),len(tid))


def projection(x):
    u,s,_=np.linalg.svd(x,full_matrices=False)
    return u[:,s>1.e-10*s[0]]


def residual(q,y):
    return y-q@(q.T@y)


def harmonic(t,x,p):
    phase=t*2*np.pi/p
    return np.hstack((x[:,:2]*np.cos(phase)[:,None],x[:,:2]*np.sin(phase)[:,None]))


class Search:
    def __init__(self,z):
        self.z=z
        v=z.g%3==2
        k=~v
        self.v,self.k=v,k
        self.n=dict(visits=len(z.y),original=z.original,ambiguous=z.ambiguous,groups=len(np.unique(z.g)),
                    n_search=k.sum(),n_validate=v.sum(),g_search=len(np.unique(z.g[k])),
                    g_validate=len(np.unique(z.g[v])))
        self.ok=k.sum()>=22 and v.sum()>=12 and self.n["g_search"]>=10 and self.n["g_validate"]>=6
        if not self.ok:
            return
        self.q=projection(z.x[k])
        self.qv=projection(z.x[v])
        self.grp=np.unique(z.g[v],return_inverse=True)[1]
        span=np.ptp(z.t[k])
        freq=np.linspace(1/800,1/20,int(np.ceil(8*span*(1/20-1/800)))+1)
        p=1/freq
        p=p[(p<320)|(p>410)]
        phase=z.t[k,None]*2*np.pi/p
        phi=np.concatenate([f(phase)[:,:,None]*z.x[k,None,:2] for f in (np.cos,np.sin)],axis=-1)
        phi=residual(self.q,phi.reshape(k.sum(),-1)).reshape(phase.shape+(4,)).transpose(1,0,2)
        gram=phi.transpose(0,2,1)@phi
        ev=np.linalg.eigvalsh(gram)
        keep=(ev[:,0]>0)&(ev[:,-1]<=1.e4*ev[:,0])
        self.period=p[keep]
        self.trans=phi[keep].transpose(0,2,1)
        self.inv=np.linalg.inv(gram[keep])
        self.ok=bool(len(self.period))

    def best(self,y):
        r=residual(self.q,y[self.k])
        h=self.trans@r
        b=(self.inv@h[:,:,None])[:,:,0]
        gain=(b*h).sum(axis=1)
        i=np.argmax(gain)
        return self.period[i],b[i],gain[i],float(np.sum(r*r))

    def evaluate(self,y,rng,trials=NPHASE):
        if not self.ok:
            return dict(**self.n,status="insufficient")
        p,b,gain,rss=self.best(y)
        z=self.z
        val=self.v
        d=harmonic(z.t[val],z.x[val],p)
        phase0=d@b
        phase90=d@np.r_[b[2:],-b[:2]]
        r=residual(self.qv,y[val])
        pr=residual(self.qv,phase0)
        obs=2*r@pr-pr@pr
        mult=(r@pr)/(pr@pr)
        beats=0
        for start in range(0,trials,1024):
            phi=rng.uniform(0,2*np.pi,(min(trials-start,1024),self.n["g_validate"]))
            trial=(np.cos(phi)[:,self.grp]*phase0+np.sin(phi)[:,self.grp]*phase90)
            t=residual(self.qv,trial.T)
            beats+=int(np.sum((2*(r@t)-np.sum(t*t,axis=0))>=obs))
        pv=(1+beats)/(1+trials)
        ok=obs>0 and .5<=mult<=1.5 and pv<=THRESH
        a=np.linalg.svd(b.reshape(2,2),compute_uv=False)
        return dict(**self.n,status="ok",period=p,a_mas=a[0],axis_ratio=a[1]/a[0],search_gain=gain,
                    search_rss0=rss,valid_gain=obs,valid_rss0=r@r,valid_scale=mult,phase_p=pv,flag=int(ok))


def main():
    report=[]
    for item in load("epoch_inputs.csv"):
        if item["product"]!="EPOCH_ASTROMETRY":
            continue
        code,sid=item["code"],item["source_id"]
        summary=dict(code=code,source_id=sid)
        if int(item["visits"]):
            c=curve(sid)
            result=Search(c).evaluate(c.y,np.random.default_rng(int(sid)))
            print(code,result["status"],result.get("period",""),result.get("phase_p",""),flush=True)
        else:
            result=dict(status="absent")
        report.append(dict(**summary,**result))
    save("epochs.csv",report)


if __name__=="__main__":
    main()
