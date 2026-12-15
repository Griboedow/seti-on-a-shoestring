"""Conditional Newtonian sensitivity check, independent of the radio spectra.

The integration uses astrocentric osculating elements at a common epoch.
Adjust the two inner periods and phases to recover both photometric anchors
before comparing the synthetic timing variations to straight ephemerides.
"""
import json
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from astropy.constants import au
from core import ROOT, DAY, C, GM, H1, ANCHORS, anomaly, receiver
from model import nominal, _orbital_log
from accuracy import scans, NT, DT

AU=au.value
G=GM*DAY**2/AU**3
START=7125.5
END=8767.5
ORBIT=['b','c','d','f','h']


def initial(params,planets):
    masses=[params['mass']]
    xyz=[np.zeros(3)]
    vel=[np.zeros(3)]
    for k in planets:
        P,Tc,ec,es,K=[params[k+'_'+s] for s in ('P','Tc','ec','es','K')]
        inc=params.get(k+'_i',np.pi/2)
        u,e,r,_,_=anomaly(np.array([START]),P,Tc,ec,es,inc)
        u,r=u[0],r[0]
        n=2*np.pi/P
        q=0.
        for _ in range(4):
            a=(G*masses[0]/((1-q)*n*n))**(1/3)
            q=K*DAY*np.sqrt(1-e*e)/(AU*n*a*np.sin(inc))
        masses.append(masses[0]*q/(1-q))
        p=np.array([1.,0.,0.])
        h=np.array([0.,np.cos(inc),np.sin(inc)])
        xyz.append(a*r*(np.cos(u)*p+np.sin(u)*h))
        vel.append(n*a/np.sqrt(1-e*e)*(-(np.sin(u)+es)*p+(np.cos(u)+ec)*h))
    state=np.array([xyz,vel])
    m=np.array(masses)
    state-=np.average(state,axis=1,weights=m)[:,None,:]
    return state.ravel(),m


def integrate(par,planets,rtol):
    y0,m=initial(par,planets)
    diag=np.eye(len(m))
    def rhs(t,y):
        r,v=y.reshape(2,-1,3)
        delta=r[None,:,:]-r[:,None,:]
        d2=np.sum(delta**2,axis=2)+diag
        acc=(G*m[None,:]*d2**(-1.5))[:,:,None]*delta
        return np.concatenate([v.ravel(),np.sum(acc,axis=1).ravel()])
    sol=solve_ivp(rhs,[START,END],y0,method='DOP853',rtol=rtol,atol=rtol*1.e-3,dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    return sol.sol,m


def conjunctions(sol,m,j,tguess):
    t=tguess.copy()
    for _ in range(6):
        s=sol(t).reshape(2,-1,3,len(t))
        r,v=s[:,j]-s[:,0]
        g=(r[:2]*v[:2]).sum(axis=0)
        gp=(v[:2]**2).sum(axis=0)-G*(m[0]+m[j])*(r[:2]**2).sum(axis=0)/(r**2).sum(axis=0)**1.5
        t-=g/gp
    assert (r[2]>0).all() and (gp>0).all() and np.abs(g/gp).max()*DAY<1e-4
    return t


def test(label,params,planets,rtol,radio,timeline):
    par=params.copy()
    truth={k:np.linspace(a,b,n+1) for k,(a,b,n,*_) in ANCHORS.items()}
    for it in range(5):
        sol,m=integrate(par,planets,rtol)
        adj={}
        for k in ('b','c'):
            calc=conjunctions(sol,m,planets.index(k)+1,truth[k])
            adj[k]=truth[k]-calc
        worst=max(abs(z[[0,-1]]).max() for z in adj.values())*DAY
        print(label,'pass',it+1,'anchor error (s)',round(worst,6),flush=True)
        if worst<.02:break
        for k,z in adj.items():
            par[k+'_Tc']+=z[0]
            par[k+'_P']+=(z[-1]-z[0])/(len(z)-1)
    if worst>=.02:raise ArithmeticError('Unconverged transit anchors')
    traj=sol(radio.ravel()).reshape(2,-1,3,*radio.shape)
    out={}
    for k,z in adj.items():
        j=planets.index(k)+1
        ttv=-z*DAY
        inseason=(truth[k]>=radio.min())&(truth[k]<=radio.max())
        timeline.extend(dict(case=label,planet=k,cycle=i,linear_bjd=t+2450000.,
                             nbody_minus_linear_s=ttv[i],during_campaign=inseason[i])
                        for i,t in enumerate(truth[k]))
        # Compare velocities at identical coordinate times, omitting the light
        # path and relativistic corrections from BOTH models in this comparison.
        p=params.copy()
        for name in set(ORBIT)-set(planets):p[name+'_K']=0.
        for b in (k,'star') if k=='b' else (k,):
            vz=traj[1,0 if b=='star' else j,2]*AU/DAY
            kepler=_orbital_log(radio,p,b,False,False)
            dlog=-np.log1p(-vz/C)-kepler
            err=H1*np.expm1(dlog-dlog[0,0])
            rec=dict(max_abs_shift_from_first_Hz=float(np.max(np.abs(err[:,0]))),
                     max_abs_shift_18s_Hz=float(np.max(np.abs(err[:,1]-err[:,0]))),
                     max_abs_shift_scan_Hz=float(np.max(np.abs(err[:,2]-err[:,0]))))
            if b!='star':
                rec.update(mass_Earth=float(m[j]*332946.05),
                           initial_P_d=float(par[k+'_P']),initial_Tc=float(par[k+'_Tc']),
                           all_max_TTV_s=float(np.max(abs(ttv))),all_rms_TTV_s=float(np.sqrt(np.mean(ttv**2))),
                           campaign_max_TTV_s=float(np.max(abs(ttv[inseason]))),
                           campaign_rms_TTV_s=float(np.sqrt(np.mean(ttv[inseason]**2))),
                           anchor_max_error_s=float(worst))
            out[b]=rec
    return out


if __name__=='__main__':
    s=scans()
    epochs=s.loc[s.on,'mjd'].to_numpy()[:,None]+np.array([0.,DT,NT*DT])/DAY
    radio=receiver(epochs)[0].reshape(epochs.shape)
    timeline=[]
    outputs={}
    # Repeat the nominal calculation with a tighter tolerance to distinguish
    # finite integration error from perturbations with fixed timing endpoints.
    for name,p,planets,rtol in [('nominal',nominal(),ORBIT,1e-10),
                                ('tight',nominal(),ORBIT,1e-11),
                                ('no_f',nominal(),['b','c','d','h'],1e-10),
                                ('free_b',nominal('free_b'),ORBIT,1e-10),
                                ('both_circular',dict(nominal(),c_ec=0.,c_es=0.),ORBIT,1e-10)]:
        outputs[name]=test(name,p,planets,rtol,radio,timeline)
        print(name,outputs[name],flush=True)
        pd.DataFrame(timeline).to_csv(ROOT/'timing.csv',index=False,float_format='%.14g')
        (ROOT/'dynamics.json').write_text(json.dumps(outputs,indent=2,allow_nan=False)+'\n')
