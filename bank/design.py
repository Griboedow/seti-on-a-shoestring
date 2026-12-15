"""Linear pilot on synthetic orbits to compare lattice density and tail coverage.

The final nonlinear test in overlap.py uses a different seed, the full
spectroscopic uncertainty ensemble and a separate intercept optimizer.
"""
import numpy as np
from scipy.spatial import cKDTree
from basis import (F0,STEP,NT,TIMES,ON,CENTRE,SIGMA,metric,lattice,
                   predict,PITCH,RADIUS,BETA,SCALE,ROTATION)
from overlap import write_csv


def pilot(y,v,scale,z,eps):
    h = .01
    step = h*np.diag(SIGMA)
    q = predict(np.vstack([CENTRE,CENTRE+step,CENTRE-step]),TIMES)[:,ON,:]
    j = (q[1:4,:,1]-q[4:,:,1])/(2*h)*F0
    q0 = q[0,:,1]
    w = np.abs(q[0,:,2]-q[0,:,0])/NT*F0
    tree = cKDTree(y*scale)
    result = []
    for i in range(0,len(z),256):
        x = z[i:i+256]@v.T
        _,ids = tree.query(x*scale,k=16)
        df = ((x[:,None,:]-y[ids])@v@j)/q0
        # The weighted median minimizes sum |center error| / width^2.
        sorter = np.argsort(df,axis=-1)
        cum = np.cumsum((q0/w**2)[sorter],axis=-1)
        middle = np.argmax(cum>=cum[...,-1:]*.5,axis=-1)
        index = np.take_along_axis(sorter,middle[...,None],axis=-1)
        med = np.take_along_axis(df,index,axis=-1)
        phase = eps[i:i+len(x)]
        lower = np.floor((med+phase)/STEP)*STEP-phase
        choices = lower[:,:,None,:]+np.array([0,STEP])[:,None]
        d = np.abs(df[:,:,None,:]-choices)/w*q0
        rho = (np.maximum(0,1-d)/w).sum(axis=-1)/np.sum(1/w)
        jmax = np.argmax(rho.reshape(len(x),-1),axis=-1)
        sel = d.reshape(len(x),-1,len(ON))[np.arange(len(x)),jmax]
        result.append(np.column_stack([np.max(rho,axis=(1,2)),
            np.mean(np.maximum(0.,1-sel),axis=-1),np.max(sel,axis=-1)]))
    a,b,c = np.vstack(result).T
    return dict(snr_mean=np.mean(a),snr_p05=np.quantile(a,.05),snr_median=np.median(a),
                power_median=np.median(b),max_fraction_median=np.median(c),
                all_below_half_width=np.mean(c<.5),snr_below_0p7=np.mean(a<.7))


def pitch_for_count(s,r,beta,n):
    lo,hi = .07,.7
    for _ in range(15):
        d = (lo+hi)/2
        if len(lattice(s,d,r,beta))>n:
            lo = d
        else:
            hi = d
    return hi


def main():
    rng = np.random.default_rng(53539)
    z = rng.normal(size=(2048,3))
    eps = rng.uniform(-STEP/2,STEP/2,size=(len(z),1,1))
    output = []
    for exp in [2.,3.,3.5]:
        s,v = metric(exp)
        for radius,beta in [(2.85,0.),(3.1,0.),(3.15,.12),(3.25,.25),
                            (3.35,.35),(3.5,.5),(3.6,.65)]:
            d = pitch_for_count(s,radius,beta,56000)
            y = lattice(s,d,radius,beta)
            output.append(dict(weight=exp,radius=radius,beta=beta,pitch=d,orbits=len(y),
                               **pilot(y,v,s,z,eps)))
    for n in (15000,30000,45000,59411):
        d = PITCH if n==59411 else pitch_for_count(SCALE,RADIUS,BETA,n)
        y = lattice(SCALE,d,RADIUS,BETA)
        output.append(dict(weight=3.,radius=RADIUS,beta=BETA,pitch=d,orbits=len(y),
                           **pilot(y,ROTATION,SCALE,z,eps)))
    write_csv("pilot.csv",output)
    print("Final pilot",output[-1])


if __name__=="__main__":
    main()
