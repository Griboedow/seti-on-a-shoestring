"""Synthetic eclipsing binaries sharing the real archive sampling."""
from eclipse import STEP,sep,Orbit,wrap,overlap
import numpy as np
from scipy.optimize import brentq

def mean_anomaly(nu,e):
    E=2*np.arctan2(np.sqrt(1.-e)*np.sin(.5*nu),np.sqrt(1.+e)*np.cos(.5*nu))
    return E-e*np.sin(E)

def projection(m,e,w,b):
    # Solve Kepler's equation for e <= 0.03 and project in units of a.
    E=m
    for _ in range(4):E=E-(E-e*np.sin(E)-m)/(1.-e*np.cos(E))
    x=np.cos(E)-e
    y=np.sqrt(1.-e*e)*np.sin(E)
    a=x*np.cos(w)-y*np.sin(w)
    z=x*np.sin(w)+y*np.cos(w)
    return np.hypot(a,b*z),z

def loss(t,p,contact):
    u,v=contact
    mid=(u+v)/2.
    dt=np.abs(wrap((t-mid)/p))*p
    return np.clip(.5+(.5*(v-u)-dt)/STEP,0.,1.)

def real(t,orb,j,w):
    edges=[]
    for k,d in [(j,w),(1-j,2*orb.s-w)]:
        c=orb.centre(k)
        edges.append((c-orb.half(d),c+orb.half(d)))
    return t*0.+1.-sum(loss(t,orb.p,u) for u in edges),edges

def binary(t,base,wide,e,w):
    """The smaller foreground star blocks the brighter surface at conjunction A."""
    p=base.p
    m0=mean_anomaly(.5*np.pi-w,e)
    m1=mean_anomaly(1.5*np.pi-w,e)
    a=base.a
    c=a+p*((m1-m0)/(2*np.pi)%1.)
    def distance(u):
        return projection(m0+(u-a)*(2*np.pi/p),e,w,base.b)
    # The stellar overlap and the midpoint contacts use the same two radii.
    k=(2*base.s-wide)/wide
    f=np.zeros_like(t)
    for sub in [-.4,-.2,0.,.2,.4]:
        d,z=distance(t+sub*STEP)
        r=d/base.s
        flux=np.where(z>0,1.,.52)
        depth=k*k/(1.+.52*k*k)
        f+=.2*(1.-depth*flux*overlap(r,k)*(1.-.30*np.minimum(1.,r)**2))
    edges=[]
    for centre,d in [(c,wide),(a,2*base.s-wide)]:
        def err(u):return distance(u)[0]-d
        if err(centre)>=0:return f,None,None
        left=brentq(err,centre-.245*p,centre)
        right=brentq(err,centre,centre+.245*p)
        edges.append((left,right))
    return f,1.-sum(loss(t,p,u) for u in edges),edges
