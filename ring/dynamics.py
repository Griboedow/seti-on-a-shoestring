"""Check phase dependence just outside LHS 1817 with massless test particles.

The published long simulations supply the primary scale. This independent,
short check samples initially circular, prograde orbits in the same plane.
"""
import numpy as np
import pandas as pd
from pathlib import Path

ROOT = Path(__file__).resolve().parent
MASSES = [.50, .64, 1.03, 1.11]
RADIUS = np.arange(184, 275, 2)/100
PHASES = 16
END = 2000


def integrate(steps, ecc=.0063):
    wd, radius, phase = np.meshgrid(MASSES, RADIUS, np.arange(PHASES), indexing='ij')
    mu = .27 / (wd.ravel() + .27)
    # G M_total = a_binary = 1. The M star starts to the right of the WD.
    n = 1 - mu
    r = radius.ravel()
    phi = phase.ravel() * (2*np.pi/PHASES)
    dt = 2*np.pi / steps
    mean = np.arange(steps) * dt
    E = mean.copy()
    for _ in range(5):
        E -= (E - ecc*np.sin(E) - mean)/(1-ecc*np.cos(E))
    x12 = np.cos(E) - ecc
    y12 = np.sin(E)*np.sqrt(1-ecc**2)
    x, y = r*np.cos(phi), r*np.sin(phi)
    vx, vy = -y/r**1.5, x/r**1.5
    initial = np.arange(len(r))
    dropped = np.full(len(r), np.inf)
    rmin, rmax = r.copy(), r.copy()
    # Kick-drift-kick with analytic Kepler positions for the stars.
    for j in range(steps*END):
        k = j % steps
        if j % 8 == 0:
            s = np.sqrt(x*x+y*y)
            ok = (s >= 1.) & (s <= 8.)
            if not np.all(ok):
                dropped[initial[~ok]] = j / steps
                x,y,vx,vy,mu,n,initial,s = (v[ok] for v in (x,y,vx,vy,mu,n,initial,s))
            if j >= steps*(END-100):
                rmin[initial] = np.minimum(rmin[initial], s)
                rmax[initial] = np.maximum(rmax[initial], s)
        dx = x + mu*x12[k]
        dy = y + mu*y12[k]
        sx = dx - x12[k]
        sy = dy - y12[k]
        f1 = n / (dx*dx+dy*dy)**1.5
        f2 = mu / (sx*sx+sy*sy)**1.5
        delta = dt if j else dt/2
        vx -= delta*(dx*f1+sx*f2)
        vy -= delta*(dy*f1+sy*f2)
        x += dt*vx
        y += dt*vy
    result=[]
    for mass in MASSES:
        for a in RADIUS:
            take = (wd.ravel()==mass) & (r==a)
            kept = take & np.isinf(dropped)
            result.append(dict(steps=steps, wd_mass=mass, radius_over_binary=a,
                               n=PHASES, survive_250=int((dropped[take]>=250).sum()),
                               survive_2000=int(kept.sum()),
                               min_r_last100=float(rmin[kept].min()) if np.any(kept) else np.nan,
                               max_r_last100=float(rmax[kept].max()) if np.any(kept) else np.nan))
    return pd.DataFrame(result)


if __name__ == '__main__':
    data=pd.concat([integrate(n) for n in (64,128)],ignore_index=True)
    data.to_csv(ROOT/'dynamics.csv',index=False,float_format='%.7g')
    for key,g in data.groupby(['steps','wd_mass']):
        print(key, 'first all-phase survival',g.loc[g.survive_2000==PHASES,'radius_over_binary'].min(),
              'last failure',g.loc[g.survive_2000<PHASES,'radius_over_binary'].max())
