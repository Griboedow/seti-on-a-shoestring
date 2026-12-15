"""Band-integrated emission and two-source radiative equilibrium for LHS 1817."""
import numpy as np
from astropy.constants import G, M_sun, R_sun, L_sun, au, pc, c, h, k_B, sigma_sb
from inputs import responses, dynamics_grid

GM, RS, LS, AU, PC = (G.value*M_sun.value, R_sun.value, L_sun.value, au.value, pc.value)
C, H, K, SIG = c.value, h.value, k_B.value, sigma_sb.value
TUNIT = (LS/(16*np.pi*SIG*AU**2))**.25
STABILITY = dynamics_grid()
# Angles sample a phase-mixed ensemble in the circular binary approximation.
COS = np.cos((np.arange(24)+.5)*2*np.pi/24)


def ptype(mu,e):
    return 1.60+5.10*e-2.22*e*e+4.12*mu-4.27*e*mu-5.09*mu**2+4.61*(e*mu)**2


def stype(mu,e):
    return .464-.380*mu-.631*e+.586*mu*e+.150*e**2-.198*mu*e**2


def binary(obs,n=1,mass=.64,seed=1817):
    """Propagate a mass envelope and spectroscopic inputs, not an orbit posterior."""
    rng = np.random.default_rng(seed)
    def draw(mean,err):
        return np.full(n,mean,dtype=float) if n==1 else rng.normal(mean,err,n)
    m = draw(.27,.01)
    wd = rng.uniform(.50,1.11,n) if mass is None else draw(mass,0.)
    # Approximate the correlated gravity and temperature range in O'Brien Table 3.
    g = 10.**np.interp(wd,[.5,.6,1.11],[7.87,8.,8.80])/100
    twd = np.interp(wd,[.5,.6,1.11],[6200.,6300.,7200.])
    rwd = np.sqrt(GM*wd/g)/RS
    lwd = 4*np.pi*SIG*(RS*rwd)**2*twd**4/LS
    lm = draw(.008,.0002)
    tm = draw(3220.,67.)
    p = draw(.30992678,.00000048)*86400
    ecc = np.hypot(draw(-.0002,.0033),draw(.0053,.0032)) if n>1 else draw(.0063,0)
    mf = draw(.06321,.00048)
    sin_i = (mf*(m+wd)**2/wd**3)**(1/3)
    sep = (GM*(m+wd)*(p/(2*np.pi))**2)**(1/3)/AU
    mu = m/(m+wd)
    crit = sep*STABILITY((mu,ecc))
    return dict(m=m,wd=wd,lm=lm,lwd=lwd,tm=tm,twd=twd,rwd=rwd,mu=mu,e=ecc,
                d=1000/draw(obs['plx'],obs['plx_err']),sep=sep,am=sep*(1-mu),aw=sep*mu,
                inc=np.rad2deg(np.arcsin(sin_i)),crit=crit,hw=sep*ptype(mu,ecc),
                crit_circular=sep*STABILITY((mu,np.zeros_like(ecc))),
                s_m=sep*stype(1-mu,ecc),s_wd=sep*stype(mu,ecc))


class Grains:
    """Emission per projected pi R_sun^2, at one parsec, in Vega-relative flux."""
    def __init__(self, knee=10.,beta=0.,w4_factor=1.):
        self.knee, self.beta = knee,beta
        t = self.T = np.geomspace(60.,9600.,1601)
        def emissivity(w_um):
            return np.minimum(1., (knee/w_um)**beta)
        if beta==0:
            self.planck_mean = np.ones_like(t)
        else:
            x = np.linspace(.001,42.,1601)
            w_um = 1.e6*(H*C/K)/(t[:,None]*x)
            weight = x**3 / np.expm1(x)
            self.planck_mean = np.trapezoid(emissivity(w_um)*weight,x,axis=1)/np.trapezoid(weight,x)
        self.heat = (t/TUNIT)**4 * self.planck_mean
        self.flux = []
        for wave,resp in responses(w4_factor):
            # In SI, B_lambda is W m^-2 m^-1 sr^-1 and the solid angle is pi (R/d)^2.
            part = 2*H*C**2*resp*emissivity(wave*1e6)/wave**5 * (np.pi*(RS/PC)**2)
            signal = np.trapezoid(part/np.expm1((H*C/K)/(wave*t[:,None])),wave,axis=1)
            self.flux.append(signal)

    def spectrum(self,temperature):
        assert np.min(temperature)>self.T[0] and np.max(temperature)<self.T[-1]
        return np.stack([np.interp(temperature,self.T,f) for f in self.flux],axis=-1)

    def heating(self,b,radius,mode):
        r = np.atleast_1d(radius)[...,None]
        sep,am,aw = (b[i][:,None] for i in ['sep','am','aw'])
        if mode=='CB':
            dm, dw = r*r+am*am-2*r*am*COS, r*r+aw*aw+2*r*aw*COS
        elif mode=='WD':
            dm,dw = sep*sep+r*r-2*sep*r*COS, r*r
        elif mode=='M':
            dm,dw = r*r, sep*sep+r*r-2*sep*r*COS
        elif mode=='point':
            dm=dw=r*r
        else:
            raise ValueError(mode)
        absorbed = [b[l]*np.interp(b[t],self.T,self.planck_mean) for l,t in [('lm','tm'),('lwd','twd')]]
        return absorbed[0][:,None]/dm+absorbed[1][:,None]/dw

    def ensemble(self,b,radius,mode='CB'):
        heating = self.heating(b,radius,mode)
        assert np.min(heating)>self.heat[0] and np.max(heating)<self.heat[-1]
        temperature = np.interp(heating,self.heat,self.T)
        flux = self.spectrum(temperature).mean(axis=-2)/b['d'][:,None]**2
        # The isotropic reradiated bolometric luminosity follows the absorbed power.
        lum = np.mean(heating,axis=-1)*(RS/AU)**2/4
        return flux,lum,temperature


def contributions(obs,b,bb):
    """Empirical M-star template, with the direct WD spectrum added consistently."""
    ratios = 10**(.4*obs['median'])
    wd = bb.spectrum(b['twd'])*(b['rwd']/b['d'])[:,None]**2
    m = (10**(-.4*obs['K'])-wd[:,0,None])*ratios
    return m+wd[:,1:],ratios


def net_spectrum(flux,ratios):
    # Subtract the excess assigned to the empirical M star by normalizing at Ks.
    return flux[...,1:]-flux[...,0,None]*ratios
