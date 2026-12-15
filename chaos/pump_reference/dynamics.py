"""Vary the third-harmonic drive phase across each packet and on continuous streams."""
from pathlib import Path
import sys
import hashlib
import json
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"pump_budget"))
from engine import DESIGNS
from physics import GPU, D, W, SIGMA, initial, measure, radius, matrix, wrap, probability

N=4096
LEVELS=(0,3,6,9,18,36)
HALF=np.array([1,-1])[:,None]
DIFF=np.array([1.,-2.,1.])


def pin(name):
    for k,digest in json.loads((HERE/(name+".json")).read_bytes()).items():
        b=(HERE/k).read_bytes()
        if not k.endswith((".npz",".png")):
            b=b.replace(b"\r\n",b"\n")
        assert hashlib.sha256(b).hexdigest()==digest,k


def drives():
    rng=np.random.default_rng(81162)
    noise=rng.normal(size=(N,3))
    for sd in LEVELS:
        yield str(sd),noise*np.deg2rad(sd)
    yield "uniform",rng.uniform(-np.pi,np.pi,size=(N,3))
    a,b=rng.uniform(-np.pi,np.pi,size=(N,2)).T
    yield "affine",a[:,None]+b[:,None]*np.arange(3)


def schedule():
    rng=np.random.default_rng(81163)
    signs=2*rng.integers(2,size=(16,N))-1
    return signs,rng.uniform(-np.pi,np.pi,size=(16,N,4))


class Variable(GPU):
    def __init__(self):
        super().__init__()
        src=(HERE.parent/"pump_window"/"dynamics.cl").read_text().split("__kernel")[0]
        src+=(HERE/"vary.cl").read_text()
        program=self.cl.Program(self.ctx,src).build(options=["-cl-std=CL1.2"])
        self.update=self.cl.Kernel(program,"advance_variable")
        self.carriers={}

    def change(self,z,pars,gamma,sign=0,rate=128):
        assert len(z)==len(gamma)
        if np.ndim(sign):
            q=np.empty_like(z)
            for s in (-1,1):
                subset=sign==s
                if subset.any():
                    q[subset]=self.change(z[subset],pars,gamma[subset],s,rate)
            return q
        n=4*pars[0]*rate
        key=n,rate
        flags=self.cl.mem_flags
        if key not in self.carriers:
            t=1.5*W/rate*np.arange(2*n+1)
            self.carriers[key]=self.buf(np.column_stack((np.sin(t),np.cos(t))),flags.READ_ONLY)
        p=self.buf(np.column_stack((np.cos(gamma),np.sin(gamma))),flags.READ_ONLY)
        state=self.buf(z,flags.READ_WRITE)
        u,v,w,c=matrix(pars,sign)
        self.update(self.queue,(len(z),),None,state,self.carriers[key],p,u.tobytes(),
                    v.tobytes(),w.tobytes(),np.int32(n),np.float64(1/rate),c.tobytes())
        out=np.empty_like(z,order="C")
        self.cl.enqueue_copy(self.queue,out,state,is_blocking=True)
        assert np.isfinite(out).all()
        return out

    def trial(self,z,pars,phase,sign,rate=128):
        q1=self.change(z,pars,phase[:,0],rate=rate)
        q2=self.change(q1,pars,phase[:,1],sign,rate)
        q3=self.change(q2,pars,phase[:,2],rate=rate)
        angle,valid=measure(z,q1,q3)
        return q3,np.stack((angle,radius(z),radius(q1),radius(q3)),axis=-1)


def paired(e,z,pars,p,rate=128):
    return np.stack([e.trial(z,pars,p,s,rate)[1] for s in (1,-1)])


def stream(e,z,pars):
    seq=[]
    signs,phases=schedule()
    for s,p in zip(signs,phases):
        q3,r=e.trial(z,pars,p,s)
        z=e.change(q3,pars,p[:,3])
        seq.append(r)
    return np.stack(seq)


def simulate():
    pin("forecast")
    pin("model")
    e=Variable()
    print(e.device,flush=True)
    records={}
    for name,pars in DESIGNS.items():
        z=e.run(initial(N,81161),pars,cycles=64)
        records[name+"_initial"]=z
        for key,p in drives():
            q=paired(e,z,pars,p)
            records[name+"_"+key]=q
            if key=="0":
                first,third=e.packet(z,pars)
                angle,keep=measure(z,first,third[1:])
                np.testing.assert_allclose(q[...,0],angle,atol=1e-8,rtol=0.)
            if key=="uniform":
                fine=paired(e,z[::64],pars,p[::64],256)
                records[name+"_fine"]=fine
                v=(q[:,::64,1:].min(axis=-1)>=.1)&(fine[...,1:].min(axis=-1)>=.1)
                print(name,"uniform refined",abs(wrap(fine[...,0]-q[:,::64,0]))[v].max(),flush=True)
        if name=="slow":
            records["stream"]=stream(e,z,pars)
    output=HERE/"measured.npz"
    if not output.exists():
        np.savez_compressed(output,**records)
    else:
        with np.load(output,allow_pickle=False) as b:
            for k,v in records.items():
                np.testing.assert_allclose(v,b[k],atol=1e-8,rtol=1e-8)


if __name__=="__main__":
    simulate()
