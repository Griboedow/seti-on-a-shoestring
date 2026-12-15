"""Independent unit-mass equation integration and Gauss quadrature of pump work."""
import numpy as np
from scipy.integrate import solve_ivp
from engine import HERE, DESIGNS


def integrate(z, signs, pars):
    s, a, k = pars
    length = 4*s
    w = 2*np.pi
    unit = .5*w*w
    kappa, eps, alpha, beta = 25*k/s, 2.2/s, 1.6*a/s, .02/s
    dw = signs*.995*np.pi/(32*length)
    delta = (w+dw)**2-w*w
    scale = np.array([1.,w,1.,2*w])
    state = z*scale

    def solve(index, start):
        def rhs(t,q):
            x,u,y,v = q.reshape(-1,4).T
            f,g = -w*w*x, -4*w*w*y
            if index == 2:
                f -= delta*x
                g -= alpha*v
            if index == 3:
                f += 2*eps*x*y
                g += eps*x*x
            if index == 4:
                f -= alpha*u
            if index == 1:
                strength = kappa*np.sin(3*w*t)
                f += strength*y-beta*u**3
                g += strength*x-beta*v**3
            return np.stack((u,f,v,g),axis=1).ravel()
        sol = solve_ivp(rhs,(0,length),start.ravel(),method="DOP853",rtol=3e-12,
                        atol=1e-13, max_step=1/32,dense_output=index==1)
        assert sol.success
        return sol.y[:,-1].reshape(-1,4),sol.sol

    def energies(q):
        x,u,y,v=q.T
        return np.stack((.5*((w*x)**2+u**2),.5*((2*w*y)**2+v**2)))
    b,_ = solve(2,state)
    c,_ = solve(3,b)
    d,_ = solve(4,c)
    end,dense = solve(1,d)
    e0,e2,e3,e4,e1 = map(energies, (state,b,c,d,end))
    stiffness = .5*delta*np.stack((state[:,0]**2,-b[:,0]**2))
    link = eps*np.stack((-b[:,0]**2*b[:,2],c[:,0]**2*c[:,2]))
    lost = e2.sum(axis=0)+link.sum(axis=0)-e3.sum(axis=0)
    # Use separate quadratures on subdivisions bounded by pump zero crossings.
    nodes,weights = np.polynomial.legendre.leggauss(12)
    t = ((np.arange(48*length)[:,None]+(1+nodes)/2)/48).ravel()
    x,u,y,v = dense(t).reshape(len(z),4,len(t)).transpose(1,0,2)
    driver = -3*w*kappa*np.cos(3*w*t)*x*y
    def integral(r):
        return (r.reshape(len(z),-1,len(nodes))@weights).sum(axis=1)/96
    wp,pp = integral(driver), integral(np.maximum(driver,0))
    loss = integral(beta*(u**4+v**4))
    dx,dy = (e3-e4)[0],(e0-e2)[1]
    wc,pc = stiffness.sum(axis=0),stiffness.clip(0).sum(axis=0)
    wl,pl = link.sum(axis=0),link.clip(0).sum(axis=0)
    net = wp+wc+wl
    delta_e=(e1-e0).sum(axis=0)
    work=np.stack((net,pp+pc+pl,wc,pc,wl,pl,wp,pp,loss,dx,dy,delta_e,
                   e0.sum(axis=0),net-loss-dx-dy-delta_e,-lost,e1.sum(axis=0)),axis=1)
    return end/scale,work/unit


def check():
    rows = {}
    with np.load(HERE/"integrals.npz",allow_pickle=False) as b:
        for name,pars in DESIGNS.items():
            field = lambda k:b[name+"_test_"+k][::8]
            end,work = integrate(field("start"),field("sign"),pars)
            assert len(end)==4 and np.max(np.abs(work[:,13:15])) < 2e-7
            scale = np.maximum(1.,work[:,1,None])
            err = abs(work-field("work"))/scale
            res = dict(max_signed=float(err[:,0].max()), max_positive=float(err[:,1].max()),
                       all_work=float(err.max()), state=float(abs(end-field("end")).max()),
                       balance=float(np.abs(work[:,13:15]).max()))
            print(name,res,flush=True)
            assert res["all_work"] < .001 and res["state"] < .001
            rows[name]=res
    return rows


if __name__=="__main__":
    check()
