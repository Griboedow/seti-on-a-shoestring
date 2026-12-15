"""Check the sky prediction on injected photocentre orbits and time-group omissions."""
from fit import *

def draw(m):
    A,U,y,g=arrays(m)
    coeff=np.linalg.lstsq(np.c_[A,U],y,rcond=None)[0]
    rem=y-np.c_[A,U]@coeff
    model=A@coeff[:5]
    rng=np.random.default_rng(62541817)
    cases=[]
    for i in range(256):
        omega=rng.uniform(-np.pi,np.pi)
        hand=rng.choice([-1,1])
        noise=rem*rng.choice([-1.,1.],g.max()+1)[g]
        for incl in [0.,27.8,36.3]:
            orbit=np.zeros(4) if not incl else coeff[4]*orbit_vector([np.deg2rad(incl),omega],hand,0.)
            yy=model+noise+U@orbit
            model_m=m.copy()
            model_m['al']=yy
            r,detail,delta=held(model_m,seed=510000+i,draws=999)
            test=dict(found=np.nan,wd_mass=np.nan,recovered_hand=np.nan,correct_choice=np.nan)
            if incl:
                sol=estimate(A,U,yy,both=False)
                test.update(found=sol['inc_deg'],wd_mass=sol['wd_mass'],recovered_hand=sol['hand'],
                       correct_choice=(sol['inc_deg']<32.05)==(incl<32.05))
            cases.append(dict(trial=i,angle=incl,omega=omega,hand=hand,rank=r['rank'],
                              passed=r['passed'],gain=r['improvement'],**test))
    z=pd.DataFrame(cases)
    z.to_csv(ROOT/'injected.csv',index=False,float_format='%.11g')
    print(z.groupby('angle').agg(passed=('passed','sum'),med=('found','median'),correct=('correct_choice',lambda s:int((s==True).sum()))).to_string(),flush=True)

def omission(m):
    cases=[]
    for k in m.group.unique():
        obs=m[m.group!=k].copy()
        A,U,y,g=arrays(obs)
        row=estimate(A,U,y)
        r,_,_=held(obs,draws=999,seed=190000+k)
        cases.append(dict(omitted=k,removed=len(m)-len(obs),inclination=row['inc_deg'],mass=row['wd_mass'],rms=row['rms'],
                          rank=r['rank'],improvement=r['improvement']))
    z=pd.DataFrame(cases)
    print(z.agg(['min','max']).round(5).to_string(),flush=True)
    z.to_csv(ROOT/'delete_group.csv',index=False,float_format='%.11g')

def verify(m):
    A,U,y,g=arrays(m)
    # Reconstruct the late forecast in a different order with least squares.
    isearly=m.train.to_numpy()
    a=np.vstack([A.T,U.T]).T
    beta=np.linalg.pinv(a[isearly])@y[isearly]
    h=~isearly
    sky=np.linalg.pinv(A[h])
    measured=y[h]-A[h]@(sky@y[h])
    pred=U[h]@beta[5:]
    pred=pred-A[h]@(sky@pred)
    forecast=pd.read_csv(ROOT/'binary_test.csv')
    assert np.allclose(measured,forecast.measured,atol=1.e-7)
    assert np.allclose(pred,forecast.predicted,atol=1.e-7)
    group=np.unique(g[h],return_inverse=True)[1]
    d=np.random.default_rng(1817).uniform(0,2*np.pi,(group.max()+1,9999))
    output=pd.read_csv(ROOT/'shifts.csv.gz')
    for j in [0,1,7,111,9998]:
        inc=d[:,j][group]
        rotation=rotate(U[h],inc)
        estimate_y=rotation@beta[-4:]
        gain=measured@measured-np.linalg.norm(residual(A[h],y[h]-estimate_y))**2
        assert np.isclose(gain,output.binary.iloc[j+1],atol=2.e-8)
    # Approximation used in bootstrap against re-averaging actual CCD equations.
    b=inputs('binary')
    for shift in [-1,1]:
        period=P+shift*.00000096
        epoch=T0-shift*.00058
        exact=basis(b,period,epoch)[ORB].groupby(b.transit_id).mean().loc[m.transit_id].to_numpy()
        d=2*np.pi*((m.bjd.to_numpy()-epoch)/period-(m.bjd.to_numpy()-T0)/P)
        assert np.max(abs(exact-rotate(U,d)))<1.e-7
    print('Independent projection, five phase shifts and perturbed CCD timings agree.',flush=True)

if __name__=='__main__':
    m=visits(inputs('binary'))
    verify(m)
    omission(m)
    draw(m)
