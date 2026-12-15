"""Direct and reflected rays for a small plane fixed in a circular orbit's local frame."""
from pathlib import Path
import numpy as np,pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
pl=pd.read_csv(ROOT.parent/'doppler/orbits.csv').query("hostname=='HD 39091'").iloc[0]
P=pl.pl_orbper
T=pl.pl_tranmid-2457000.
I=np.deg2rad(pl.pl_orbincl)
K=pl.kp
V=K/np.sin(I)
FRAC=1.170*695700/(pl.pl_orbsmax*149597870.7)
RHO=np.arcsin(FRAC)
XR=np.array([1.,0.,0.])
GRID=np.arange(360)/360
GRID=GRID[abs(np.sin(2*np.pi*GRID))*K>=45.]
U1,U2=.30,.22

def obs(f):
    a=2*np.pi*np.asarray(f)
    return np.stack((np.sin(I)*np.cos(a),-np.sin(I)*np.sin(a),np.zeros_like(a)+np.cos(I)),axis=-1)

def normal(center):
    q=obs(center)-XR
    return q/np.linalg.norm(q,axis=-1,keepdims=True)

def rays(center,phase):
    n=obs(phase)
    m=normal(center)
    d=np.sum(n*m,axis=-1)
    k=n-2.*d[...,None]*m
    r2=(k[...,1]**2+k[...,2]**2)/FRAC**2
    mu=np.sqrt(np.clip(1.-r2,0.,1.))
    limb=1-U1*(1-mu)-U2*(1-mu)**2
    beta=np.sum(obs(center)*m,axis=-1)
    weight=np.where((r2<=1.)&(k[...,0]>0.)&(d>0.),d/beta*limb,0.)
    velocity=V*(k[...,1]-n[...,1])
    return weight,velocity,k

def exposure(center,bjd,seconds,n=17):
    off=(np.arange(n)+.5)/n-.5
    phase=(np.asarray(bjd)[...,None]-2457000.-T+np.asarray(seconds)[...,None]*off/86400.)/P
    w,v,_=rays(center,phase)
    norm=w.sum(axis=-1)
    return w.mean(axis=-1),np.sum(w*v,axis=-1)/np.where(norm>0,norm,np.nan)

def coverage():
    a=pd.read_csv(ROOT.parent/'doppler/manifest.csv').query("host=='HD 39091'").copy()
    a['instrument']='HARPS'
    b=pd.read_csv(ROOT/'selection.csv').query('t_exptime<=1800').copy()
    b['instrument']='ESPRESSO'
    # Observatory timestamps only for planning. Re-evaluate the exact times from the spectra.
    b['bjd']=b.t_min+2400000.5+.5*b.t_exptime/86400
    b['exptime']=b.t_exptime
    records=[]
    for f in GRID:
        row={'phase':f,'central_rv':K*np.sin(2*np.pi*f)}
        for d,k in [(a,'harps'),(b,'espresso')]:
            w,v=exposure(f,d.bjd,d.exptime)
            row[k]=int(np.sum(w>=.45))
        row['eligible']=row['harps']>=2 and row['espresso']>=1
        records.append(row)
    data=pd.DataFrame(records)
    data.to_csv(ROOT/'coverage.csv',index=False,float_format='%.14g')
    print(len(a),len(b),len(data),data.eligible.sum())
    print(data[data.eligible].describe().round(3).to_string())

def test():
    w,v,k=rays(GRID,GRID)
    assert np.allclose(k,XR) and np.allclose(w,1.) and np.allclose(v,K*np.sin(GRID*2*np.pi))
    q=np.arange(-.04,.04,.00001)
    w,v,k=rays(GRID[:,None],GRID[:,None]+q)
    assert np.allclose(np.sum(k*k,axis=2),1.)
    n=obs(GRID[:,None]+q)
    # Plane reflection reverses only the ray component normal to the plane.
    m=normal(GRID)[:,None,:]
    assert np.allclose(np.sum((n+k)*m,axis=2),0.)
    assert np.allclose(np.cross(k-n,m),0.)
    durations=(w>0).sum(axis=1)*1.e-5*P*24
    print('Duration in hours',durations.min(),durations.max(),'R*/a',FRAC,'speed',K)
    assert durations.min()>3. and durations.max()<4.25
    assert np.allclose(rays(GRID,(GRID+.1)%1)[0],0.)

if __name__=='__main__':test();coverage()
