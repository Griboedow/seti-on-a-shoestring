"""An illuminated cylindrical rim around LHS 1817, with real WISE response curves."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'ring'))
from inputs import photometry
from physical import binary,Grains,contributions,net_spectrum,TUNIT,RS,AU
sys.path.insert(0,str(ROOT.parent/'phase'))
from wise import visit,fit,series
from orbit import P,T0

MASSES=[.6,.7,.8,.9,1.]
BANDS=['W2','W3','W4']
obs=photometry()
bb=Grains()
measured=10**(-.4*obs['mag'])
data=pd.read_csv(ROOT.parent/'phase'/'wise.csv')
data=data[(data.source=='LHS1817')&data.quality&(data.band>=2)]
# The released phase preserves finer timing than a 13-significant-digit BJD.
data['bjd']=T0+P*(np.rint((data.bjd-T0)/P-data.phase)+data.phase)
campaigns={(run,int(band)-2):visit(g) for (run,band),g in data.groupby(['run','band'])}

def binary_parameters(mass):
    b=binary(obs,mass=mass)
    base,ratios=contributions(obs,b,bb)
    return {k:float(v[0]) for k,v in b.items()},base[0],ratios

def curve(b,r,faces,mode,n=512,reverse=False):
    # phi = 0 places the M star behind the white dwarf. The far side of the
    # rim is then closest to the M star and visible to the observer.
    a=2*np.pi*np.arange(n)/n
    cos=np.cos(a)
    c=-cos if reverse else cos
    rr=np.atleast_1d(r)[:,None]
    def power(name,rho):
        d2=rr**2+rho**2-2*rr*rho*c
        incidence=(rr-rho*c)/np.sqrt(d2)
        return b[name]*incidence/d2
    P=power('lm',b['am'])+power('lwd',-b['aw'])
    temp=TUNIT*(4*P/faces)**.25
    intensity=bb.spectrum(temp)
    if mode=='rim':
        # The projected area 4 R H sin(i) is exact for continuous azimuth.
        k=np.maximum(cos,0)
        k/=k.sum()
    elif mode=='patch':
        k=np.zeros(n)
        k[0]=1
    elif mode=='isotropic':
        # Isolated spherical grains absorb over their geometric cross section.
        heat=sum(b[name]/(rr**2+rho**2-2*rr*rho*c) for name,rho in [('lm',b['am']),('lwd',-b['aw'])])
        temp=TUNIT*heat**.25
        intensity=bb.spectrum(temp)
        k=np.full(n,1/n)
    else:raise ValueError(mode)
    smooth=np.fft.irfft(np.fft.rfft(intensity,axis=1)*np.fft.rfft(k)[None,:,None],n=n,axis=1)
    assert np.allclose(intensity.mean(axis=1),smooth.mean(axis=1),rtol=1.e-10,atol=1.e-15)
    scale=4*(rr[:,0]*AU/RS)**2*np.sin(np.deg2rad(b['inc']))/(np.pi*b['d']**2)
    return smooth*scale[:,None,None],temp

def evaluate(mass,faces,mode,grid,n=512):
    b,base,ratios=binary_parameters(mass)
    R=b['crit']*grid
    S,T=curve(b,R,faces,mode,n)
    # S is flux at H/R=1 or the equivalent projected area for a patch.
    mean=S.mean(axis=1)
    net=net_spectrum(mean,ratios)
    assert np.all(net>0)
    h=(measured[1]-base[1])/net[:,1]
    primary=base[None,:]-h[:,None]*mean[:,:1]*ratios
    flux=primary[:,None,:]+h[:,None,None]*S[:,:,1:]
    total=base[None,:]+h[:,None]*net
    assert np.allclose(total,flux.mean(axis=1)) and np.allclose(total[:,1],measured[1])
    phi=np.arange(n)/n
    cos,si=np.cos(2*np.pi*phi),np.sin(2*np.pi*phi)
    fc=np.einsum('ipb,p->ib',S[:,:,1:],cos)*2/n
    fs=np.einsum('ipb,p->ib',S[:,:,1:],si)*2/n
    assert np.max(abs(fs)/net)<1.e-10
    A=h[:,None]*fc/total
    amp=np.ptp(flux,axis=1)/total
    d=dict(wd_mass=mass,faces=faces,mode=mode,inclination=b['inc'],crit_au=b['crit'],multiple=grid,radius_au=R,
           h_equiv=h,temp_min=T.min(axis=1),temp_max=T.max(axis=1))
    for j,key in enumerate(BANDS):
        d['base_'+key]=base[j]
        d['net_'+key]=net[:,j]
        d['cos_'+key]=fc[:,j]
        d['mag_'+key]=-2.5*np.log10(total[:,j])
        d['a_'+key]=A[:,j]
        d['range_'+key]=amp[:,j]
    for (run,j),v in campaigns.items():
        w=v.phase.to_numpy()*n
        k=np.floor(w).astype(int)%n
        f=w-np.floor(w)
        pred=(1-f)*flux[:,k,j]+f*flux[:,(k+1)%n,j]
        angle=2*np.pi*v.phase.to_numpy()
        X=np.c_[np.ones(len(v)),np.cos(angle),np.sin(angle)]
        e=v.error.to_numpy()
        H=np.linalg.pinv(X/e[:,None])/e[None,:]
        p=pred@H.T
        label=('mar' if run=='four' else 'sep')+'_'+BANDS[j]
        d['amp_'+label]=np.hypot(p[:,1],p[:,2])/p[:,0]
        d['peak_'+label]=np.where(d['amp_'+label]>1.e-10,np.arctan2(p[:,2],p[:,1])/(2*np.pi),np.nan)
    return pd.DataFrame(d)

def checks():
    b,base,ratios=binary_parameters(.8)
    r=b['crit']
    for faces in [1,2]:
        A,T=curve(b,r,faces,'rim')
        B,_=curve(b,r,faces,'rim',reverse=True)
        assert np.allclose(np.roll(A,256,axis=1),B,rtol=1.e-10,atol=1.e-15)
        static,_=curve(dict(b,am=0,aw=0),r,faces,'rim')
        assert np.max(np.ptp(static,axis=1)/static.mean(axis=1))<1.e-10
        iso,_=curve(b,r,faces,'isotropic')
        assert np.max(np.ptp(iso,axis=1)/iso.mean(axis=1))<1.e-10
        high,_=curve(b,r,faces,'rim',n=2048)
        err=np.max(abs(A-high[:,::4])/high[:,::4])
        print('convergence',faces,err,flush=True)
        assert err<1.e-4
        # Direct integral at three phases without an FFT.
        k=np.maximum(np.cos(np.arange(512)*2*np.pi/512),0)
        fac=4*(r*AU/RS)**2*np.sin(np.deg2rad(b['inc']))/(np.pi*b['d']**2)
        for j in [0,53,256]:
            direct=np.average(np.roll(bb.spectrum(T[0]),j,axis=0),axis=0,weights=k)*fac
            assert np.allclose(direct,A[0,j],atol=1.e-16,rtol=1.e-9)
    original=pd.read_csv(ROOT.parent/'phase'/'harmonics.csv')
    for (run,j),v in campaigns.items():
        ref=original[(original.source=='LHS1817')&(original.run==run)&(original.band==j+2)].iloc[0]
        t,y,e=series(v)
        w=fit(t,y,e)[0]
        assert abs(np.hypot(*w[1:])/w[0]-ref.frac)<1.e-7

def main():
    checks()
    grid=np.geomspace(1,5,121)
    tables=[]
    for mass in MASSES:
        for mode,faces in [('isotropic',4),('rim',1),('rim',2),('patch',1),('patch',2)]:
            tables.append(evaluate(mass,faces,mode,grid))
    t=pd.concat(tables,ignore_index=True)
    t.to_csv(ROOT/'grid.csv.gz',index=False,float_format='%.13g',compression=dict(method='gzip',mtime=0))
    edge=t[t.multiple==1]
    edge.to_csv(ROOT/'edge.csv',index=False,float_format='%.11g')
    print(edge[edge.wd_mass==.8][['mode','faces','inclination','crit_au','temp_min','temp_max','h_equiv','mag_W2','mag_W4',
             'a_W2','a_W3','a_W4','amp_mar_W2','amp_mar_W3','amp_mar_W4','amp_sep_W2']].round(5).to_string(index=False))

if __name__=='__main__':main()
