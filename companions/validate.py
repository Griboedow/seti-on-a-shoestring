"""Unblind the listed RVS-validation visits after a separate signed-velocity freeze."""
from train import *
from scipy.optimize import minimize_scalar

TRIALS=19999
SCALES=np.arange(-60,61)/20.


def shifted(batch,mode,rng,n):
    # Shift the physical mean anomaly, keeping the exact spacings inside a visit group.
    if mode=="NSS":
        row=next(z for z in load("solutions.csv") if z["code"]==batch.code and z["table"]=="two_body_orbit")
    else:
        row=next(z for z in load("c48_fits.csv") if z["agis"]=="1" and z["mode"]=="colour"
                 and int(z["mean"])==int(mode=="mean"))
    per=num(row,"period") if mode=="NSS" else num(row,"p")
    phase=rng.random((n,batch.ng))
    tt=batch.t+per*phase[:,batch.group]
    return dict(variants(batch.code,tt))[mode]


def evaluate(batch,q):
    code=batch.code
    assert code==q["code"] and batch.part=="valid"
    if code in NEW:
        assert batch.n>=8 and batch.ng>=5
    mode=q["mode"]
    sign,gamma,alpha,g0,a0=(num(q,k) for k in ("sign","gamma","contrast","gamma_static","contrast_static"))
    v=sign*batch.wave[mode]
    frozen={row["transit_id"]:row for row in load("rvs_frozen.csv") if row["code"]==code}
    exact=np.array([num(frozen[o.meta["transit_id"]],"v") for o in batch.obs])
    assert np.max(abs(exact-gamma-v))<1e-8
    def gains(velocity,contrast):
        dots,norms=batch.profile(velocity)
        return 2*contrast*dots-contrast**2*norms
    sta=gains(np.full(batch.n,g0),a0)
    fit=gains(exact,alpha)
    other=gains(gamma-v,alpha)
    per_transit=[]
    for j,item in enumerate(batch.obs):
        per_transit.append(dict(code=code,transit_id=item.meta["transit_id"],bjd_tcb=item.meta["bjd_tcb"],
                  group=item.meta["group"],v=exact[j],dv=v[j],noise=item.noise,n_pixels=item.mask.sum(),
                  static=sta[j],moving=fit[j],opposite=other[j],gain=fit[j]-sta[j]))
    score=np.sum(fit-sta)
    opposite=np.sum(fit-other)
    rng=np.random.default_rng(int(batch.obs[0].meta["source_id"]))
    null=shifted(batch,mode,rng,TRIALS)
    trials=[]
    for first in range(0,len(null),400):
        g=gains(gamma+sign*null[first:first+400],alpha)
        trials.extend(np.sum(g-sta[:,None],axis=0))
    p=(1+np.sum(np.asarray(trials)>=score))/(1+len(trials))
    scale_scores=gains(gamma+SCALES[:,None]*v,alpha).sum(axis=0)-sta.sum()
    best=SCALES[scale_scores.argmax()]
    # Descriptive profile using the same contrast and catalogue-centred gamma grid.
    scores=[]
    for delta in np.arange(-30,31.):
        g=gains(batch.systemic+delta+SCALES[:,None]*v,alpha)
        scores.append(g.sum(axis=0)-sta.sum())
    scores=np.array(scores)
    idx=np.unravel_index(scores.argmax(),scores.shape)
    profile=[dict(code=code,scale=x,fixed_score=sc,profiled_score=pr)
             for x,sc,pr in zip(SCALES,scale_scores,scores.max(axis=0))]
    ok=score>0 and opposite>0 and p<=.025 and .5<=best<=1.5
    result=dict(code=code,mode=mode,n=batch.n,groups=batch.ng,sign=sign,contrast=alpha,
                median_noise=np.median([s.noise for s in batch.obs]),fixed_gamma=gamma,
                static_gain=sta.sum(),moving_gain=fit.sum(),difference=score,over_opposite=opposite,
                phase_rank=p,best_scale=best,free_gamma=batch.systemic+idx[0]-30.,free_scale=SCALES[idx[1]],
                passes=int(ok),min_delete_group=min(np.sum((fit-sta)[batch.group!=g]) for g in set(batch.group)))
    return result,per_transit,profile


def main():
    report,visits,profile=[],[],[]
    for q in load("rvs_training.csv"):
        code=q["code"]
        b=Batch(code,"valid",unlock=True)
        ans,aux,prof=evaluate(b,q)
        report.append(ans)
        visits.extend(aux)
        profile.extend(prof)
        save("rvs_validation.csv",report)
        save("rvs_visits.csv",visits)
        save("rvs_profile.csv",profile)
        print(ans,flush=True)


if __name__=="__main__":
    main()
