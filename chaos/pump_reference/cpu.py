"""Independent phase-shifted pump integration in displacement-velocity coordinates."""
import numpy as np
from scipy.integrate import solve_ivp
from dynamics import D, W, HERE, DESIGNS, drives


def cycle(z,pars,command,phase):
    s,a,k=pars
    length=4*s
    for stage in (2,3,4,1):
        def rhs(t,state):
            x,u,y,v=state.reshape(-1,4).T
            f,g=-W**2*x,-4*W**2*y
            if stage==2:
                f=-(W+command*.995*D/length)**2*x
                g-=1.6*a/s*v
            elif stage==3:
                f+=4.4/s*x*y
                g+=2.2/s*x*x
            elif stage==4:
                f-=1.6*a/s*u
            else:
                gain=25*k/s*np.sin(3*W*t+phase)
                f+=gain*y-.02/s*u**3
                g+=gain*x-.02/s*v**3
            return np.stack((u,f,v,g),axis=1).ravel()
        sol=solve_ivp(rhs,(0.,length),z.ravel(),method="DOP853",rtol=3e-11,atol=1e-13)
        assert sol.success
        z=sol.y[:,-1].reshape(-1,4)
    return z


def audit(b):
    phases=dict(drives())["uniform"]
    for name,pars in DESIGNS.items():
        stored=b[name+"_uniform"]
        start=b[name+"_initial"]
        valid=np.flatnonzero(stored[...,1:].min(axis=(0,2))>=.1)
        ix=valid[np.linspace(0,len(valid)-1,4,dtype=int)]
        p=phases[ix]
        z=start[ix]*[1.,W,1.,2*W]
        first=cycle(z,pars,0,p[:,0])
        phasor=lambda r:r[:,0]-1j*r[:,1]/W
        errors=[]
        for j,s in enumerate((1,-1)):
            second=cycle(first,pars,s,p[:,1])
            third=cycle(second,pars,0,p[:,2])
            r=phasor(z)**2*phasor(first).conj()**3*phasor(third)
            expected=stored[j,ix,0]
            errors.extend(abs(np.angle(r*np.exp(-1j*expected))))
            assert np.min(np.abs(phasor(third)))>=.1
        print(name,len(errors),"CPU comparisons, max radian deviation",max(errors),flush=True)
        assert max(errors)<.003


if __name__=="__main__":
    with np.load(HERE/"measured.npz",allow_pickle=False) as b:
        audit(b)
