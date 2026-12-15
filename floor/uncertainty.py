"""Propagate scan fit errors and bootstrap the calibration stars in pairs."""
from measure import ROOT,np,pd,save

def simulate(d,m,rng,n=8192):
    f=pd.read_csv(ROOT/'target.csv')
    f=f[f.run==('four' if m==0 else 'three')]
    x=2*np.pi*f.phase.to_numpy()
    a=np.c_[np.ones(len(f)),np.cos(x),np.sin(x)]
    y,w=f.y.to_numpy(),f.w.to_numpy()
    cov=np.linalg.inv(a.T@(w[:,None]*a))
    best=cov@(a.T@(w*y))
    cov*=max(1.,np.dot(w,(y-a@best)**2)/(len(y)-3))
    draws=rng.multivariate_normal(best,cov,size=n)
    amp=np.hypot(draws[:,1],draws[:,2])
    ref=d.pivot(index='star',columns='visit',values='mean')
    late=ref.iloc[:,2:].div(ref[m],axis=0)
    late=late[(late.index!=0)&(late.count(axis=1)>=10)].to_numpy()
    target=d[d.star==0].set_index('visit').sort_index().iloc[2:]
    assert len(target)==21
    med=[]
    for i in range(0,n,128):
        r=late[rng.integers(0,len(late),size=(128,len(late)))]
        z=np.nanmedian(r,axis=1)
        z[np.isfinite(r).sum(1)<10]=np.nan
        # Repeat the choice of detector orientation in approximate annual pairs.
        j=2*rng.integers(0,10,(128,10))
        idx=np.c_[j,j+1,np.full(128,20)]
        t=rng.normal(target['mean'].to_numpy(),target.error.to_numpy(),size=z.shape)
        med.append(np.nanmedian(np.take_along_axis(t/z,idx,axis=1),axis=1))
    v=np.concatenate(med)
    loss=draws[:,0]-v
    return dict(loss=loss,ratio=loss/amp,residual=amp-loss)

def run():
    d=pd.read_csv(ROOT/'fits.csv')
    rows=[]
    for j in (0,1):
        for k,a in simulate(d,j,np.random.default_rng(8877+j)).items():
            lo,mid,hi=np.quantile(a,[.025,.50,.975])
            rows.append(dict(early=j,quantity=k,lo=lo,median=mid,hi=hi))
    x=pd.DataFrame(rows)
    print(x.round(3).to_string(index=False))
    save(x,'intervals.csv')

if __name__=='__main__':run()
