"""Intercept event in a rectilinear barycentric model. No spectrum or hit frequencies."""
import os
for v in ('OMP_NUM_THREADS','MKL_NUM_THREADS','OPENBLAS_NUM_THREADS'):os.environ[v]='1'
from pathlib import Path
import numpy as np,pandas as pd,sys,json,hashlib
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path[:0]=[str(ROOT.parent/s) for s in ('twoframes','twins')]
import sky,fetch
C=299792.458
HI=1420405751.77
YEAR=365.25
LY=3.261563777
ARCMIN=10800./np.pi
LIMIT=5./ARCMIN

def save(d,k):
    d.to_csv(ROOT/k,index=False,lineterminator='\n',float_format='%.16g')

def vectors(a,d,p,ma,md,rv):
    n=sky.xyz(a,d)
    east=sky.xyz(a+90.,np.zeros(len(a)))
    north=np.cross(n,east)
    v=rv[:,None]*n+4.74047046/p[:,None]*(ma[:,None]*east+md[:,None]*north)
    return n,1000./p,v

def receivers():
    q=fetch.load('stars')
    use=(q.Plx>=10.)&(q.e_Plx<=.1*q.Plx)&(q.RUWE<1.4)&(q.RV.abs()>=15.)&q.e_RV.between(0.,2.)
    b=q.loc[use,['GaiaEDR3','RA_ICRS','DE_ICRS','Plx','pmRA','pmDE','RV','e_RV']].dropna()
    return b.reset_index(drop=True)

def transmitters():
    p=sky.CACHE/'geometry.csv'
    if not p.exists():sky.main()
    s=pd.read_csv(p)
    return s[(s.Plx>=5.)&(s.e_Plx<=.2*s.Plx)].sort_values(['mjd','scan']).reset_index(drop=True)

def propagate(pos,vel,dt):
    # Input positions are seen at retarded times. dt is a difference of reception epochs.
    return pos+vel/C*(dt/LY)/(1.+sky.dot(vel,sky.unit(pos))[:,None]/C)

def solve(xa,va,xb,vb):
    da,db=[np.linalg.norm(z,axis=1) for z in (xa,xb)]
    direct=-sky.unit(xa)
    gap=np.linalg.norm(xb-xa,axis=1)
    for _ in range(5):
        dt=gap-da+db
        future=xb+vb/C*dt[:,None]
        gap=np.linalg.norm(future-xa,axis=1)
    k=sky.unit(future-xa)
    now=sky.unit(xb-xa)
    def angle(v):
        return np.arctan2(np.linalg.norm(np.cross(direct,v),axis=1),sky.dot(direct,v))*ARCMIN
    gamma=1./np.sqrt(1.-sky.dot(vb,vb)/C**2)
    fac=(1.-sky.dot(va,k)/C)/(1.-sky.dot(va,direct)/C)/(gamma*(1.-sky.dot(vb,k)/C))
    return dict(miss_arcmin=angle(k),static_arcmin=angle(now),lead_years=dt*LY,
                beyond=sky.dot(future,direct)>0.,ssb_hz=HI*fac)

def run():
    a,b=transmitters(),receivers()
    print(len(a),a.hip.nunique(),len(b),flush=True)
    na,da,va=vectors(*(a[k].fillna(0.).to_numpy() for k in ('RArad','DErad','Plx','pmRA','pmDE','RV')))
    nb,db,vb=vectors(*(b[k].to_numpy() for k in ('RA_ICRS','DE_ICRS','Plx','pmRA','pmDE','RV')))
    assert np.isfinite(va).all() and np.isfinite(vb).all() and np.linalg.norm(vb,axis=1).max()<.01*C
    yr=2000.+(a.mjd.to_numpy()-51544.5)/YEAR
    xa=propagate(na*da[:,None],va,(yr[:,None]-1991.25))
    # Broad cone about the retarded antipode. Buffer exceeds twice the light-time motion.
    u=sky.unit(xa)
    speed=np.linalg.norm(vb,axis=1)/C
    rows=[]
    for i,r in enumerate(a.itertuples()):
        beta=np.arcsin(np.minimum(1.,np.sin(LIMIT)*(1.+da[i]*1.05/db)))+4.*speed+.001
        j=np.flatnonzero(nb@u[i] <= -np.cos(beta))
        if not len(j):continue
        xb=propagate(nb[j]*db[j,None],vb[j],yr[i]-2016.)
        outcome=solve(np.broadcast_to(xa[i],xb.shape),np.broadcast_to(va[i],xb.shape),xb,vb[j])
        for h in np.flatnonzero((outcome['miss_arcmin']<=5.)&outcome['beyond']):
            l=j[h]
            z={key:outcome[key][h] for key in outcome if key!='beyond'}
            rows.append(dict(scan=r.scan,hip=int(r.hip),on=r.on,receiver=b.GaiaEDR3.iat[l],
                a_pc=da[i],b_pc=db[l],rv=b.RV.iat[l],rv_err=b.e_RV.iat[l],
                a_rv_known=bool(np.isfinite(r.RV)),**z,
                hz=z['ssb_hz']*r.B,drift=z['ssb_hz']*r.dB))
    d=pd.DataFrame(rows).sort_values(['miss_arcmin','hip','receiver','scan'])
    c=d.drop_duplicates(['hip','receiver'])
    out=dict(transmitters=int(a.hip.nunique()),receivers=len(b),scans=len(a),aligned_pairs=len(c),
       aligned_stars=int(c.hip.nunique()),primary_stars=int(d[d.on].hip.nunique()),predictions=len(d),
       static_misses=int((c.static_arcmin>5.).sum()),min_arcmin=float(c.miss_arcmin.min()),
       median_lead_years=float(c.lead_years.median()))
    print(out)
    save(d,'rays.csv')
    (ROOT/'counts.json').write_text(json.dumps(out,indent=2)+'\n',newline='\n')
if __name__=='__main__':run()
