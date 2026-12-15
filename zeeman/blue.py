"""Estimate the white-dwarf G fraction from BP and check the remaining spectral shape."""
from diagnostic import *
from get import get
BETA=.0726
WEIGHTS=[0.,.03,BETA,.1,.2]
def fit(r,w):
    # Unit-G red and ordinary hydrogen-atmosphere templates. Fix the metric
    # before prediction to avoid optimizing it on the target spectrum.
    v=regularize((1.-BETA)**2*scatter(r)+BETA**2*scatter(w))
    mu=r.mean(axis=0)
    direction=w.mean(axis=0)-mu
    metric=np.linalg.inv(v)
    u=metric@direction
    u/=direction@u
    return mu,direction,metric,u

def predict(y,fit):
    centre,direction,metric,u=fit
    offset=y-centre
    beta=offset@u
    def dist(values):
        return np.sqrt(np.einsum('ij,ij->i',values@metric,values))
    base=dist(offset)
    fixed=dist(offset-BETA*direction)
    best=dist(offset-beta[:,None]*direction)
    return beta,base,fixed,best

def references():
    d,x=read()
    a,b,c,_=pair(d)
    m=x.loc[a.index].to_numpy()[:,:55]
    n=x.loc[b.index].to_numpy()[:,:55]
    r=x.loc[c.index].to_numpy()[:,:55]
    folds=np.arange(len(c))%5
    output=[]
    for i in range(len(n)):
        held=folds==i%5
        recipe=fit(r[~held],n[np.arange(len(n))!=i])
        for kind,g in [('DA',n[i]),('DAH',m[i])]:
            for f in WEIGHTS:
                if f==0 and (kind!='DA' or i>=5):continue
                y=(1-f)*r[held]+f*g
                beta,base,fixed,best=predict(y,recipe)
                output.extend(dict(pair=i,wd=kind,red=j,fraction=f,estimate=e,error=e-f,
                           pure_red=zero,fixed_beta=ref,free_beta=opt)
                    for j,e,zero,ref,opt in zip(c.index[held],beta,base,fixed,best))
    df=pd.DataFrame(output)
    save(df,'mixtures.csv')
    stats=[]
    for (wd,f),q in df.groupby(['wd','fraction']):
        stats.append(dict(wd=wd,fraction=f,trials=len(q),median=q.estimate.median(),
             low=q.estimate.quantile(.16),high=q.estimate.quantile(.84),
             mae=q.error.abs().median(),fixed_better=(q.fixed_beta<q.pure_red).mean(),
             free_residual_median=q.free_beta.median(),free_residual_p95=q.free_beta.quantile(.95)))
    save(stats,'fractions.csv')
    print(pd.DataFrame(stats).round(4).to_string(index=False),flush=True)
    return fit(r,n),df

def evaluate():
    assert (ROOT/'power.csv').exists()
    model,controls=references()
    get([TARGET],True)
    obs=read(True)[1].to_numpy()[:,:55]
    est,b0,b1,b2=(v[0] for v in predict(obs,model))
    out=[dict(source=TARGET,estimate=est,pure_red=b0,fixed_beta=b1,free_beta=b2)]
    for tag in ['DA','DAH']:
        sample=controls[(controls.wd==tag)&(abs(controls.fraction-BETA)<1.e-8)]
        out[0][tag+'_residual_fraction_below']=np.mean(sample.free_beta<b2)
    save(out,'observed.csv')
    print(out,flush=True)

if __name__=='__main__':
    if '--watch' in sys.argv:
        while not (ROOT/'power.csv').exists():time.sleep(60)
    if '--target' in sys.argv:evaluate()
    else:references()
