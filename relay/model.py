"""Long-cadence geometry and a four-time estimator for two-clock interactions."""
from dataclasses import dataclass
import json
from sample import ROOT, SCR, np, pd

CADENCE=29.4244/1440
SUB = CADENCE*((np.arange(9)+.5)/9-.5)
NROT=9999
PLANETS=pd.read_csv(ROOT/"planets.csv")
MASK=pd.read_csv(ROOT/"mask.csv")

@dataclass
class Quarter:
    kic:int
    number:int
    t:np.ndarray
    fields:dict
    good:np.ndarray

def load(kic,split):
    folder=SCR/str(kic)
    files=json.loads((folder/(split+".json")).read_text())
    windows=[]
    for r in files:
        q=r["quarter"]
        assert kic==r["kic"] and ((0<=q<9)==(split=="early"))
        with np.load(folder/f"q{q:02d}.npz") as f:
            cad=f["CADENCENO"]
            inds=cad-cad[0]
            span=int(inds[-1])+1
            keep=np.isfinite(f["TIME"])
            if keep.sum()<16:continue
            # Interpolate time for orbital predictions only. Never fill gaps in flux.
            base=f["TIME"][keep]-inds[keep]*CADENCE
            t=np.arange(span)*CADENCE+np.interp(np.arange(span),inds[keep],base)
            assert np.all(np.diff(t)>0)
            fields={}
            for name in f.files:
                if name in ("CADENCENO","TIME"):continue
                a=np.full(span,np.nan)
                a[inds]=f[name]
                fields[name]=a
            good=np.zeros(span,bool)
            good[inds]=keep
            good&=(fields["SAP_QUALITY"]==0)&np.isfinite(fields["SAP_FLUX"])&np.isfinite(fields["PDCSAP_FLUX"])
            for p in MASK[MASK.kepid==kic].itertuples():
                dist=abs((t-p.koi_time0bk+.5*p.koi_period)%p.koi_period-.5*p.koi_period)
                good&=dist>p.koi_duration/24+CADENCE
            windows.append(Quarter(kic,q,t,fields,good))
    return windows

def residual(q,name="PDCSAP_FLUX",extra=None):
    f=q.fields[name].copy()
    if extra is not None:f+=extra
    f[~q.good]=np.nan
    if np.isfinite(f).sum()<16:return f*np.nan,np.nan
    trend=pd.Series(f).rolling(49,center=True,min_periods=7).median().to_numpy()
    d=f-trend
    if np.isfinite(d).sum()<12:return d*np.nan,np.nan
    med=np.nanmedian(d)
    scale=1.4826*np.nanmedian(abs(d-med))
    if not np.isfinite(scale) or scale<=0:return d*np.nan,np.nan
    return np.clip(d/scale,-5.,5.),scale

def orbit(t,p,sign=1,angle=0.,time_error=0.):
    u=2.*np.pi/p.koi_period*(t[:,None]+SUB[None,:]-p.koi_time0bk-np.asarray(time_error))
    a,b=p.a_R,sign*p.koi_impact
    x=a*np.sin(u)
    y=b*np.cos(u)
    z=np.sqrt(a*a-b*b)*np.cos(u)
    clean=x*x+y*y>(1.+p.r_R)**2
    if angle:
        c,s=np.cos(np.deg2rad(angle)),np.sin(np.deg2rad(angle))
        x,y=x*c-y*s,x*s+y*c
    return x,y,z,clean

def visible(src,dst,radius,half_angle=2.):
    dx,dy,dz=src[0]-dst[0],src[1]-dst[1],dst[2]-src[2]
    sep2=dx*dx+dy*dy
    return (src[3]&dst[3]&(dz>0)&(sep2>radius**2)&
            (sep2<(dz*np.tan(np.deg2rad(half_angle)))**2)).mean(axis=1)

def shifted(t,f,delta):
    # Both bracketing cadences must be good and adjacent on the regular grid.
    target=t+delta
    j=np.searchsorted(t,target,side="right")
    inside=(j>0)&(j<len(t))
    j=np.clip(j,1,len(t)-1)
    span=t[j]-t[j-1]
    out=f[j-1]+(f[j]-f[j-1])*((target-t[j-1])/span)
    out[~inside|(span>1.1*CADENCE)]=np.nan
    return out

def corners(t,f,p,q):
    # The same support is used in each component so that D is an exact contrast.
    s=np.zeros((4,len(t)))
    num=np.zeros(len(t),dtype=int)
    for dp in (-p,p):
        a=shifted(t,f,dp)
        for dq in (-q,q):
            b=shifted(t,f,dq)
            c=shifted(t,f,dp+dq)
            good=np.isfinite(f)&np.isfinite(a)&np.isfinite(b)&np.isfinite(c)
            s[:,good]+=np.stack((f[good],a[good],b[good],c[good]))
            num+=good
    s/=np.where(num>0,num,np.nan)
    return s,num

def offsets(q):
    # Every direction at this star uses the same schedule for the population null.
    rng=np.random.default_rng([20261215,int(q.kic),int(q.number)])
    return np.r_[0,rng.integers(len(q.t),size=NROT)]

def matched(w,c,rot):
    # Entry s of each correlation is the result for np.roll(w,s).
    n=len(w)
    direct=c[0]
    value=direct-c[1]-c[2]+c[3]
    good=np.isfinite(value)
    wgood=w*good
    score=np.fft.irfft(np.conj(np.fft.rfft(w))*np.fft.rfft(np.nan_to_num(value)),n)
    den=np.fft.irfft(np.conj(np.fft.rfft(w*w))*np.fft.rfft(good.astype(float)),n)
    den[den<1.e-7]=0.
    score[den==0.]=0.
    sums=np.nansum(c*wgood[None,:],axis=1)
    assert abs(score[0]-(sums[0]-sums[1]-sums[2]+sums[3]))<1.e-7
    return score[rot],den[rot],sums,wgood

class Total:
    def __init__(self):
        self.num=np.zeros(NROT+1)
        self.weight2=np.zeros(NROT+1)
        self.sums=np.zeros(4)
        self.windows=[]
        self.pieces=[]

    def add(self,q,w,components,rot=None):
        if rot is None:rot=offsets(q)
        num,den,parts,wg=matched(w,components,rot)
        self.num+=num
        self.weight2+=den
        self.sums+=parts
        self.windows.extend(q.t[wg>0].tolist())
        self.pieces.append(dict(quarter=q.number,contrast=num[0],direct=parts[0],first=parts[1],
              second=parts[2],both=parts[3],weight2=den[0],weight=wg.sum(),n=int(np.sum(wg>0)),
              geo_weight2=w@w,usable=int(np.isfinite(components[0]).sum()),total=len(w)))

    def finish(self):
        episodes=int(len(self.windows)>0)+int(np.sum(np.diff(np.sort(self.windows))>=.25))
        quarters=int(sum(r["weight2"]>0 for r in self.pieces))
        positive=int(sum(r["contrast"]>1.e-8 for r in self.pieces))
        energy=self.weight2[0]
        ok=(episodes>=12 and quarters>=4 and energy>=12.-1.e-7)
        raw=np.divide(self.num,np.sqrt(self.weight2),out=np.zeros_like(self.num),where=self.weight2>0)
        sigma=raw[1:].std()
        usable=bool(ok and sigma>0)
        z=(raw-raw[1:].mean())/sigma if usable else np.zeros_like(raw)
        p=(1+np.sum(raw[1:]>=raw[0]-1.e-10))/(NROT+1) if usable else 1.
        summary=dict(eligible=usable,episodes=episodes,quarters=quarters,positive=positive,
                     samples=len(self.windows),weight2=energy,score=raw[0],null_sd=sigma,
                     z=z[0],rank=p,empty_rotations=int((self.weight2[1:]==0).sum()),
                     direct=self.sums[0],first=self.sums[1],second=self.sums[2],both=self.sums[3])
        return summary,z
