"""A single affine fringe fit on A. The same absolute phase origin is used in B and C."""
import sys
import numpy as np
from scipy.fft import rfft2
from scipy.optimize import minimize
from archive import FILES,ROOT,load,read,write,initial,locked

SHIFTS=np.r_[-10:-2,3:11]
ETAS=np.geomspace(.02,3.,101)


def prepared(x):
    finite=np.isfinite(x)
    ok=finite & (np.where(finite,abs(x),0).sum(axis=0)>0)[None,:]
    count=ok.sum(axis=1,keepdims=True)
    avg=np.where(ok,x,0).sum(axis=1,keepdims=True)/np.maximum(count,1)
    ok&=avg>0
    z=np.divide(x,avg,out=np.zeros_like(x),where=ok)
    z-=np.sum(z,axis=0)/np.maximum(ok.sum(axis=0),1)
    z[~ok]=0
    a=z[ok]
    limit=8*1.4826*np.median(abs(a-np.median(a)))
    return np.clip(z,-limit,limit),ok,limit


class Window:
    def __init__(self,r,key,raw=None):
        self.r,self.key=r,key
        self.raw=load(r,key) if raw is None else raw
        self.z,self.ok,self.limit=prepared(self.raw)
        self.n,self.m=self.z.shape
        self.a=r["blocks"]["A"][1]
        self.x=(np.arange(self.m)-(self.m-1)/2)/self.m
        self.y=(np.arange(self.n)+r["blocks"][key][0]-(self.a-1)/2)/self.a
        self.w=np.hanning(self.m)
        self.w/=self.w.sum()
        self.tw=np.hanning(self.n)
        self.tw/=self.tw.sum()
        self.p=self.z*self.w*self.tw[:,None]
        self.dt=r["step_s"]
        self.du=1.e6/r["bandwidth_hz"]
        self.df=1.e3/(self.dt*self.a)
        self.aperture=self.a/self.n
        self.step=6 if self.m==1024 else 8
        self.bands=((8.,48.),(48.,180.),(180.,self.m*.4))

    def ridge(self):
        power=abs(rfft2(self.p))**2
        k=np.arange(8,int(.4*self.m)+1)
        out=[]
        for eta in ETAS:
            d=np.rint(np.sqrt(k*self.du/eta)/(self.df*self.aperture)).astype(int)
            keep=(d>=5)&(d<=.4*self.n)
            l,j=k[keep],d[keep]
            if len(l)<30:
                out.append((len(l),np.nan))
                continue
            on=power[j,l]+power[-j,l]
            off=(power[j-3,l]+power[j+3,l]+power[-j-3,l]+power[-j+3,l])/2
            out.append((len(l),float(np.mean(np.log(np.maximum(on,1.e-30)/np.maximum(off,1.e-30))))))
        return out

    def track(self,delay,rate):
        # delay and rate are in units of A Fourier bins.
        fx=np.exp(-2j*np.pi*delay*self.x)
        fy=np.exp(-2j*np.pi*rate*self.y)
        return np.einsum("ij,j->i",self.z,self.w*fx)*fy

    def coefficient(self,delay,rate):
        return self.tw@self.track(delay,rate)

    def peak(self,power,band):
        lo,hi=self.bands[band]
        ds=np.arange(int(2*lo),int(2*hi)+(band==2))
        rs=np.arange(-int(.8*self.n),int(.8*self.n)+1)
        rs=rs[abs(rs)>=8]
        box=power[np.ix_(rs,ds)]
        i,j=np.unravel_index(box.argmax(),box.shape)
        start=np.array([ds[j],rs[i]])/2
        d0,r0=start
        upper=hi if band==2 else np.nextafter(hi,lo)
        low,high=(4.,.4*self.n) if r0>0 else (-.4*self.n,-4.)
        bounds=[(max(lo,d0-1),min(upper,d0+1)),(max(low,r0-1),min(high,r0+1))]
        def objective(q):
            a=self.coefficient(*q)
            return -abs(a)**2/max(box[i,j],1.e-24)
        opt=minimize(objective,start,method="L-BFGS-B",bounds=bounds,options={"ftol":1.e-12})
        d,f=opt.x if opt.fun< -1. else start
        a=self.coefficient(d,f)
        return dict(pulsar=self.r["pulsar"],band=band,delay_bin=d,rate_bin=f,delay_us=d*self.du,
                    rate_mhz=f*self.df,phase_rad=np.angle(a),visibility=2*abs(a),
                    grid_count=box.size,nyquist_us=self.du*self.m/2,nyquist_mhz=self.df*self.a/2)

    def discover(self,bands=(0,1,2)):
        assert self.key=="A"
        power=abs(rfft2(self.p,s=(2*self.n,2*self.m)))**2
        return [self.peak(power,k) for k in bands]

    def project(self,forecast):
        d,f,phase=[float(forecast[k]) for k in ("delay_bin","rate_bin","phase_rad")]
        def phasor(dx,df):
            return self.track(d+dx,f+df*self.aperture)*np.exp(-1j*phase)
        z=phasor(0,0)
        t=self.tw@z
        delays=np.stack([phasor(k,0) for k in SHIFTS])
        rates=np.stack([phasor(0,k) for k in SHIFTS])
        controls=np.r_[delays@self.tw,rates@self.tw]
        rms=np.sqrt(np.mean(abs(controls)**2))
        opposite=abs(self.coefficient(d,-f))
        def group(y):
            return y[...,:self.n//self.step*self.step].reshape(*y.shape[:-1],-1,self.step).mean(axis=-1)
        return t,rms,opposite,group(z),group(delays),z,controls


def metrics(values):
    z,rms,opposite,symbol,ref,_,_=values
    amp=abs(z)
    count=int(np.sum(symbol.real>0))
    q=np.sum(symbol**2).real/np.sum(abs(symbol)**2)
    s=np.sqrt(np.mean(symbol.real**2)/np.mean(abs(ref)**2))
    frac=count/len(symbol)
    angle=np.angle(z,deg=True)
    return dict(real=z.real,imag=z.imag,visibility=2*amp,error_deg=angle,
                control_rms=rms,opposite=opposite,amplitude_ratio=amp/rms,
                in_phase=z.real/rms,steady=int(amp>=2*rms and amp>=2*opposite and abs(angle)<=45),
                axis=q,symbol_ratio=s,symbols=len(symbol),positive=count,
                signed=int(q>=.60 and s>=2 and .20<=frac<=.80))


def align_reference(rows,bank):
    # Conditional origin translations. The phase plane shifts together within an interval.
    rng=np.random.default_rng(245659)
    score=np.empty((4096,len(rows)))
    for r in FILES:
        for key in ("B","C"):
            ix=[j for j,x in enumerate(rows) if x["pulsar"]==r["pulsar"] and x["window"]==key]
            dx,dy=rng.uniform(-.5,.5,(2,4095))
            n=np.diff(r["blocks"][key])[0]
            for j in ix:
                a=rows[j]
                q=next(m for m in bank if m["pulsar"]==a["pulsar"] and int(m["band"])==int(a["band"]))
                turn=float(q["delay_bin"])*dx+float(q["rate_bin"])*dy*n/r["blocks"]["A"][1]
                z=complex(float(a["real"]),float(a["imag"]))/float(a["control_rms"])
                score[:,j]=(z*np.exp(2j*np.pi*np.r_[0.,turn])).real
    assert [(r["pulsar"],r["band"]) for r in rows[::2]]==[(r["pulsar"],r["band"]) for r in rows[1::2]]
    best=score.reshape(4096,-1,2).min(axis=2).max(axis=1)
    return [dict(observed=best[0],draws=len(best)-1,at_least=int(sum(best[1:]>=best[0])),
                 fraction=float(np.mean(best>=best[0])),median=np.median(best[1:]),p95=np.quantile(best[1:],.95))]


def train():
    bank,arc=[],[]
    for r in FILES:
        w=Window(r,"A")
        fits=w.ridge()
        optimum=int(np.nanargmax([p[1] for p in fits]))
        for j,(count,score) in enumerate(fits):
            arc.append(dict(pulsar=r["pulsar"],eta=ETAS[j],delays=count,
                            log_contrast=score if np.isfinite(score) else "",selected=int(j==optimum)))
        bank+=w.discover()
    return bank,arc


def evaluate(bank,arc):
    rows,results,quality=[],[],[]
    archive={}
    for r in FILES:
        eta=float(next(t for t in arc if t["pulsar"]==r["pulsar"] and int(t["selected"]))["eta"])
        for key in "ABC":
            w=Window(r,key)
            quality.append(dict(pulsar=r["pulsar"],window=key,rows=w.n,channels=w.m,
                                masked=int((~w.ok).sum()),clipped=int((abs(w.z)>=w.limit).sum()),limit=w.limit))
            count,score=w.ridge()[int(np.argmin(abs(ETAS-eta)))]
            results.append(dict(pulsar=r["pulsar"],window=key,eta=eta,delays=count,
                                log_contrast=score,ratio=np.exp(score)))
            for q in bank:
                if q["pulsar"]!=r["pulsar"]:
                    continue
                v=w.project(q)
                tag=r["pulsar"]+"_"+str(q["band"])+"_"+key
                for name,arr in zip(("z","rms","mirror","symbols","control_symbols","track","controls"),v):
                    archive[tag+"_"+name]=arr
                rows.append(dict(pulsar=r["pulsar"],band=int(q["band"]),window=key,**metrics(v)))
    rows.sort(key=lambda t:(t["pulsar"],t["band"],t["window"]))
    valid=[t for t in rows if t["window"]!="A"]
    return {"quality.csv":quality,"ridge.csv":results,"fringes.csv":rows,
            "alignment.csv":align_reference(valid,bank)},archive


if __name__=="__main__":
    initial()
    if sys.argv[1]=="train":
        bank,arc=train()
        if not (ROOT/"forecast_lock.json").exists():
            write("forecasts.csv",bank)
            write("curvature_A.csv",arc)
        locked(True)
    elif sys.argv[1]=="test":
        locked()
        tables,archive=evaluate(read("forecasts.csv"),read("curvature_A.csv"))
        for name,items in tables.items():
            write(name,items)
        np.savez_compressed(ROOT/"coefficients.npz",**archive)
