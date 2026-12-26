"""Construct an illustrative pair of sinusoidal dipoles on a spotted star."""
import numpy as np
import pandas as pd
from scipy.optimize import least_squares

from colours import phot,T,toy

WD=.030
SINI=np.sin(np.deg2rad(31.32))
K=2/3*SINI
V=125.877/299792.458


def spectrum():
    w=np.linspace(600,1000,8001)
    temp=np.array([T,2600.,3000.,6674.])
    def moments(t):
        f=phot(w[None,:],t[:,None])
        return np.column_stack((np.trapezoid(f,w,axis=1),np.trapezoid(f*w,w,axis=1)))
    base=moments(temp)
    scale=base[0,0]
    eta=1-base[1:3,0]/scale
    h=1e-5
    boost=(moments(temp*(1+h))-moments(temp*(1-h)))/(2*h)
    boost[:3]/=scale
    boost[3]/=base[3,0]
    return eta,boost,toy(w)


def fit(r,a,fl,mode,grid,common=None):
    eta,boost,table=grid
    cfg=table[table.flare==fl].iloc[[0,-1]]
    base=cfg.base_nm.iloc[0]
    diff=base-cfg.hot_nm.iloc[0]
    # Two axes are passband flux and the normalized moment along the camera axis.
    L=np.array([[1.,1.],cfg.p.values])
    crowd=r.B/.003106
    mstar=crowd*(1-WD)
    M_c=r.C*a.p_relative
    M_s=(r.S-r.B)*a.p_relative+r.B*a.q_relative
    obs=np.array([[r.C,r.S],[M_c,M_s]])

    def budget(cover):
        if mode=="fixed":
            return np.array([r.B,r.B*cfg.q.iloc[0]])
        # Blackbody Doppler beaming is a logarithmic temperature derivative.
        A=mstar/(1-cover@eta)
        f=np.r_[1-cover.sum(),cover]
        db=V*(A*(f@boost[:3])-crowd*WD*(.27/.804)*boost[3])
        return np.array([db[0],(base*db[0]-db[1])/diff])

    def patches(cover):
        B=budget(cover)
        raw=obs.copy()
        raw[:,1]-=B
        cs=np.linalg.solve(L,raw)
        # Match the observed mean including the deficit of both patch types.
        A=mstar/(1-cover@eta)
        u=-cs/(K*A*eta[:,None])
        return B,u,A

    mismatch=lambda x: np.linalg.norm(patches(x)[1],axis=1)-x
    if common is not None:
        cover=common
    else:
        sol=least_squares(mismatch,[.1,.1],bounds=(0,.95),ftol=1e-14,gtol=1e-14,xtol=1e-14)
        cover=sol.x
    B,u,A=patches(cover)
    maximum=cover.sum()+np.linalg.norm(u.sum(axis=0))
    made=-K*A*L@(eta[:,None]*u)
    made[:,1]+=B
    np.testing.assert_allclose(made,obs,atol=1e-12)
    residual=np.max(abs(mismatch(cover))) if common is None else max(0.,max(mismatch(cover)))
    return dict(sector=r.sector,mode=mode,flare=fl,cover2600=cover[0],cover3000=cover[1],
                cx2600=u[0,0],sy2600=u[0,1],cx3000=u[1,0],sy3000=u[1,1],
                mean_cover=cover.sum(),max_cover=maximum,reduction=cover@eta,B=B[0],
                q=B[1]/B[0],residual=residual,feasible=(maximum<=1 and residual<1e-8))


def run():
    data=pd.read_csv("quadratures.csv").query('case=="main" and channel=="along"')
    ast=pd.read_csv("astrometry.csv").query('channel=="along"').set_index("sector")
    grid=spectrum()
    tab=pd.DataFrame([fit(r,ast.loc[r.sector],fl,mode,grid) for mode in ("fixed","spotted")
                      for fl in (8000,12000) for r in data.itertuples()])
    print(tab[["sector","mode","flare","cover2600","cover3000","max_cover","reduction","B","q","feasible"]].to_string(index=False))
    tab.to_csv("mixtures.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    run()
