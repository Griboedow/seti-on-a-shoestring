"""Reevaluate the fixed wing statistic at every possible cyclic offset."""
from wing import HERE, np, fits, pd, save, study, fetch, residual, D


def all_shifts():
    d=pd.read_csv(HERE/'cadences.csv')
    ix=d['index'].to_numpy()
    with fits.open(fetch()[0]) as hd:
        raw=hd[1].data
        t,x,y=[raw[k].astype(float) for k in ['TIME','POS_CORR1','POS_CORR2']]
        ids=np.arange(len(t))
        dt=hd[1].header['TIMEDEL']
        valid=np.isfinite(t)
        t=np.interp(ids,ids[valid],t[valid]-dt*ids[valid])+dt*ids
    X=study.nuisance(t[ix],x[ix]/.1,y[ix]/.1)
    h=study.template(t,dt,None)
    shifts=np.arange(len(h))
    result=pd.DataFrame(dict(shift=shifts))
    groups=[]
    for k in range(8):
        mask=(d.fold==k).to_numpy()
        H=h[(ix[mask,None]-shifts)%len(t)]
        quiet=d.quiet.to_numpy()[mask]
        H[~quiet,1:]=0
        G=np.zeros_like(H)
        G[:,0]=residual(X[mask],H[:,0])
        G[quiet,1:]=residual(X[mask][quiet],H[quiet,1:])
        u,v=np.nonzero(H)
        loss=H[u,v]*D
        part=d[mask].iloc[u]
        original=part.wing_dot.to_numpy()/part.wing_fraction.to_numpy()
        scale=part.wing_fraction.to_numpy()-loss*part.A_fraction.to_numpy()
        level=(part.wing_dot.to_numpy()-loss*part.A_dot.to_numpy())/scale
        delta=level-original-np.log(scale/part.wing_fraction.to_numpy())
        gains=np.bincount(v,weights=delta*G[u,v],minlength=len(shifts))
        groups.append(np.array([(H*G).sum(axis=0),d.loss.to_numpy()[mask]@G,gains]))
    for key,m in [('early',groups[:4]),('late',groups[4:]),('all',groups)]:
        E,num,extra=np.sum(m,axis=0)
        result[key+'_eligible']=E>=.60*E[0]
        result[key+'_energy']=E
        result[key]=np.divide(num,E,out=np.zeros_like(num),where=E>0)
        result[key+'_added']=np.divide(extra,E,out=np.zeros_like(extra),where=E>0)
    saved=pd.read_csv(HERE/'shifts.csv')
    check=result.iloc[saved['shift'].values]
    np.testing.assert_allclose(check['all'],saved.observed,atol=5.e-7)
    np.testing.assert_allclose(check.all_added,saved.A,atol=5.e-8)
    assert check.all_eligible.all()
    return result


def distance(z,center,precision):
    return np.sqrt(np.einsum('ij,jk,ik->i',z-center,precision,z-center))


def main():
    d=all_shifts()
    d.to_csv(HERE/'placements.csv.gz',index=False,float_format='%.12g',compression={'method':'gzip','mtime':0})
    m=d.iloc[1:]
    perf=[]
    for key in ['early','late','all']:
        null=m[m[key+'_eligible']]
        scores=null[key].to_numpy()
        actual=d[key].iloc[0]
        injected=scores+null[key+'_added'].to_numpy()
        q=np.quantile(scores,.99)
        perf.append(dict(group=key,n=len(null),actual=actual,q99=q,above=sum(scores>=actual),
                         upper=(1+sum(scores>=actual))/(1+len(null)),power=np.mean(injected>q),
                         low_A=np.quantile(injected,.01),high_A=np.quantile(injected,.99)))
    table=pd.DataFrame(perf)
    print(table.round(5).to_string(index=False))
    save(table,'sensitivity')
    valid=m[m.early_eligible&m.late_eligible]
    null=valid[['early','late']].to_numpy()
    add=valid[['early_added','late_added']].to_numpy()
    actual=d[['early','late']].to_numpy()[:1]
    obs=actual[0,0]-actual[0,1]
    names=['both','early','late','neither']
    trial=[null+add*v for v in [[1,1],[1,0],[0,1],[0,0]]]
    centers=[np.median(z,axis=0) for z in trial]
    inv=[np.linalg.inv(np.cov(z.T)) for z in trial]
    diff=np.abs(trial[0][:,0]-trial[0][:,1])
    q=np.quantile(diff,.99)
    print('observed difference',obs,'both q99',q,'upper',(1+sum(diff>=abs(obs)))/(len(diff)+1))
    out=[]
    for k,z in enumerate(trial):
        d_actual=distance(actual,centers[k],inv[k])[0]
        dists=np.array([distance(z,c,p) for c,p in zip(centers,inv)]).T
        labels=dists.argmin(axis=1)
        out.append(dict(source=names[k],n=len(z),med_early=centers[k][0],med_late=centers[k][1],
            actual_distance=d_actual,tail=(1+sum(dists[:,k]>=d_actual))/(1+len(z)),
            difference=obs,q99_constant=q,crossings=np.mean(abs(z[:,0]-z[:,1])>q),
            **{name:np.mean(labels==j) for j,name in enumerate(names)}))
    table=pd.DataFrame(out)
    print(table.round(4).to_string(index=False))
    save(table,'scenarios')


if __name__=='__main__':
    main()
