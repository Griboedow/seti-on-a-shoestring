"""One fixed-frequency along-scan equation per Gaia visit, in milliarcseconds."""
from obtain import *

DIST=16.28
APROJ=.0035702
MASS=.27
FM=.06321
TREF=2451545.+17.5*365.25

def inputs(key):
    k=IDS[key]
    a=fits.getdata(fetch(k),1)
    assert set(a['source_id'])=={k}
    def arr(name):
        return np.array([np.asarray(row,dtype=float) for row in a[name]])[:,1:]
    angle=arr('scan_pos_angle')
    p=np.broadcast_to(a['parallax_factor_al'].astype(float)[:,None],angle.shape)
    t=arr('obs_time_tcb')/NANODAY
    tcb=t+np.asarray(a['obs_time_bary_corr'],dtype=float)[:,None]/NANODAY
    y=arr('centroid_pos_al')
    e=arr('centroid_pos_error_al')
    mask=(np.isfinite(tcb+angle+p+y+e)&(abs(y)<20000)&(e>0)&(e<5)&(t>1000)&(t<4000))
    i,j=np.where(mask)
    jd=Time(2455197.5,tcb[i,j],format='jd',scale='tcb').tdb.jd
    z=pd.DataFrame(dict(transit_id=a['transit_id'][i].astype(np.int64),ccd=j+1,
        year=(tcb[i,j]+(2455197.5-TREF))/365.25,bjd=jd,angle=angle[i,j],pf=p[i,j],
        al=y[i,j],err=e[i,j],used=arr('used_by_agis_al')[i,j].astype(int)))
    return z.sort_values(['bjd','ccd']).reset_index(drop=True)

def basis(b,period=P,epoch=T0):
    u=np.deg2rad(b.angle.to_numpy())
    e,n=np.sin(u),np.cos(u)
    t=b.year.to_numpy()
    phi=2*np.pi*((b.bjd.to_numpy()-epoch)/period%1)
    s,c=np.sin(phi),np.cos(phi)
    return pd.DataFrame(dict(e=e,n=n,mu_e=t*e,mu_n=t*n,plx=b.pf,se=s*e,sn=s*n,ce=c*e,cn=c*n,
                             sin3=np.sin(3*u),cos3=np.cos(3*u),sin2=np.sin(2*u),cos2=np.cos(2*u)))

def visits(b,agis=False):
    if agis:b=b[b.used==1].copy().reset_index(drop=True)
    b=pd.concat([b,basis(b)],axis=1)
    g=b.groupby('transit_id',sort=False)
    m=g[['bjd','al','err','used','e','n','mu_e','mu_n','plx','se','sn','ce','cn','sin3','cos3','sin2','cos2']].mean()
    m['n_ccd']=g.ccd.size()
    m=m[m.n_ccd>=5].sort_values('bjd').reset_index()
    m['group']=(m.bjd.diff()>1).cumsum()
    m['train']=m.group<int(np.floor(.6*m.group.nunique()))
    m['phase']=(m.bjd-T0)/P%1
    return m

SKY=['e','n','mu_e','mu_n','plx']
ORB=['se','sn','ce','cn']
SCAN=['sin3','cos3','sin2','cos2']

def arrays(b,extra=False):
    return b[SKY+(SCAN if extra else [])].to_numpy(),b[ORB].to_numpy(),b.al.to_numpy(),b.group.to_numpy()

def axis(v):
    mat=np.asarray(v).reshape(-1,2,2)
    a,minor=np.linalg.svd(mat,compute_uv=False).T
    return a,minor

def residual(A,z):
    return z-A@np.linalg.lstsq(A,z,rcond=None)[0]

def rotate(Q,delta):
    # delta is the phase increment per row, scalar or vector of trials
    u,v=Q[:,:2],Q[:,2:]
    c,s=np.cos(delta),np.sin(delta)
    return np.column_stack((u*c[:,None]+v*s[:,None],v*c[:,None]-u*s[:,None]))

def held(m,seed=1817,draws=9999):
    u,v=m[m.train],m[~m.train]
    A,U,w,g=arrays(u)
    B,V,y,h=arrays(v)
    for X,Z,r in [(A,U,g),(B,V,h)]:
        assert len(X)>=12 and len(np.unique(r))>=6
        assert np.linalg.matrix_rank(np.column_stack([X,Z]))==9
    fit=np.linalg.lstsq(np.column_stack([A,U]),w,rcond=None)[0]
    beta=fit[-4:]
    observed=V@beta
    quad=V[:,2:]@beta[:2]-V[:,:2]@beta[2:]
    hist=np.unique(h,return_inverse=True)[1]
    d=np.random.default_rng(seed).uniform(0,2*np.pi,(hist.max()+1,draws))
    d=np.column_stack([np.zeros(len(d)),d])[hist]
    templates=observed[:,None]*np.cos(d)+quad[:,None]*np.sin(d)
    R=np.eye(len(B))-B@np.linalg.pinv(B)
    off=R@y
    pred=R@templates
    improvement=2*off@pred-(pred*pred).sum(axis=0)
    assert np.isclose(improvement[0],off@off-(residual(B,y-observed)**2).sum(),atol=1.e-7)
    a,b=axis(beta)
    out=dict(early=len(u),late=len(v),early_groups=u.group.nunique(),late_groups=v.group.nunique(),
             train_major=a[0],train_minor=b[0],**{k:x for k,x in zip(ORB,beta)},
             rms_without=np.mean(off**2)**.5,rms_with=np.mean((off-pred[:,0])**2)**.5,
             improvement=improvement[0],at_least=(improvement>=improvement[0]).sum(),
             rank=(improvement>=improvement[0]).mean(),trials=len(improvement))
    out['passed']=bool(out['improvement']>0 and out['rank']<=.01)
    detail=pd.DataFrame(dict(transit_id=v.transit_id,group=h,phase=v.phase,measured=off,predicted=pred[:,0],
                        raw_prediction=observed,residual=off-pred[:,0]))
    return out,detail,improvement

def main():
    report=[]
    scores={}
    for key in IDS:
        if not (SCR/f'{IDS[key]}.fits').exists():continue
        b=inputs(key)
        m=visits(b)
        print(key,len(b),len(m),m.group.nunique(),m.used.mean(),flush=True)
        s,detail,improve=held(m)
        report.append(dict(source=key,**s))
        print(pd.Series(s).to_string(),flush=True)
        scores[key]=improve
        b.to_csv(ROOT/f'{key}_ccd.csv',index=False,float_format='%.16g')
        m.to_csv(ROOT/f'{key}_visits.csv',index=False,float_format='%.16g')
        detail.to_csv(ROOT/f'{key}_test.csv',index=False,float_format='%.12g')
    pd.DataFrame(report).to_csv(ROOT/'test.csv',index=False,float_format='%.12g')
    pd.DataFrame(scores).to_csv(ROOT/'shifts.csv.gz',index=False,float_format='%.10g',
                                compression=dict(method='gzip',mtime=0))

if __name__=='__main__':main()
