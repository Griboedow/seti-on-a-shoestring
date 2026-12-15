"""Injection sensitivity of the two-stage weak-spectrum prediction. Run only after unblinding."""
from validate import *

NREP=150
NNULL=999


def noise_arrays(visit,rng,vs):
    # Refit the continuum and noise after injecting shifted absorption into rolled residuals.
    idx=np.arange(len(visit.raw))[None,:]
    delta=rng.integers(50,len(visit.raw)-49,size=(len(vs),1))
    yy=visit.raw[(idx+delta)%len(visit.raw)]+visit.shifted(vs)*visit.noise
    yy-=(yy@visit.q)@visit.q.T
    sigma=1.4826*np.median(abs(yy-np.median(yy,axis=1)[:,None]),axis=1)
    return np.clip(yy/sigma[:,None],-7,7),sigma


def sim(spec,code,rng):
    a=Batch(code,"train")
    b=Batch(code,"valid",unlock=True)
    truth=np.array([r["true_sign"]*r["injected_scale"] for r in spec])
    true_v=lambda batch:batch.systemic+truth[:,None]*np.vstack([batch.wave[r["true_mode"]] for r in spec])
    ids,v=a.velocities()
    dots=np.zeros((len(spec),len(ids)))
    norms=np.zeros_like(dots)
    vtrue=true_v(a)
    for i,visit in enumerate(a.obs):
        y,s=noise_arrays(visit,rng,vtrue[:,i])
        templates=visit.shifted(v[:,i])*visit.noise
        dots+=(y@templates.T)/s[:,None]
        norms+=np.sum(templates**2,axis=1)[None,:]/s[:,None]**2
    selected=[pick(ids,d,n) for d,n in zip(dots,norms)]
    # Compute cross-correlations once per visit and interpolate the simulated likelihood
    # at 0.1 km/s spacing, far below the 8.7 km/s pixel scale.
    grid=b.systemic+np.arange(-750,751)*.1
    vtrue=true_v(b)
    score=np.empty((b.n,len(spec),len(grid)),dtype=np.float32)
    static=np.zeros(len(spec))
    for j,visit in enumerate(b.obs):
        y,s=noise_arrays(visit,rng,vtrue[:,j])
        temp=visit.shifted(grid)*visit.noise
        h=y@temp.T
        bnorm=np.sum(temp*temp,axis=1)
        alpha=np.array([r["contrast"] for r in selected])/s
        score[j]=2*alpha[:,None]*h-(alpha[:,None]**2)*bnorm
        ua=np.array([r["contrast_static"] for r in selected])/s
        sel=np.rint((np.array([r["gamma_static"] for r in selected])-grid[0])*10).astype(int)
        static+=2*ua*h[np.arange(len(spec)),sel]-ua**2*bnorm[sel]
    for i,d in enumerate(selected):
        mode=d["mode"]
        v=d["sign"]*b.wave[mode]
        phase=shifted(b,mode,rng,NNULL)
        vel=d["gamma"]+np.vstack((SCALES[:,None]*v,d["sign"]*phase))
        assert np.min(vel)>grid[0] and np.max(vel)<grid[-1]
        l=np.sum([np.interp(vel[:,j],grid,score[j,i]) for j in range(b.n)],axis=0)
        fixed=l[80]
        assert abs(SCALES[80]-1)<1.e-10 and abs(SCALES[40]+1)<1.e-10
        mult=SCALES[l[:len(SCALES)].argmax()]
        p=(1+np.sum(l[len(SCALES):]>=fixed))/(1+NNULL)
        ok=fixed>static[i] and fixed>l[40] and p<=.025 and .5<=mult<=1.5
        row=spec[i]
        sign_ok=d["sign"]==row["true_sign"]
        row.update(mode=d["mode"],sign=d["sign"],delta=fixed-static[i],p=p,best=mult,
                   passes=int(ok),right_sign=int(sign_ok),right_mode=int(mode==row["true_mode"]),
                   recovered=int(sign_ok and ok and row["injected_scale"]>0))


def main():
    report=[]
    for code in NEW:
        rng=np.random.default_rng(int(rows(code,"train")[0]["source_id"])+99)
        modes=["NSS"] if code=="C23" else ["median","mean"]
        for mode in modes:
            spec=[dict(code=code,true_mode=mode,injected_scale=scale,rep=i,true_sign=(-1)**i)
                  for scale in [0,1,2] for i in range(NREP)]
            sim(spec,code,rng)
            report.extend(spec)
            print(code,mode,len(spec),flush=True)
    save("rvs_injections.csv",report)
    d=pd.DataFrame(report)
    agg=d.groupby(["code","true_mode","injected_scale"]).agg(n=("right_mode","size"),
        sign_correct=("right_sign","sum"),mode_correct=("right_mode","sum"),passes=("passes","sum"),
        passes_with_right_sign=("recovered","sum")).reset_index()
    agg.loc[agg.injected_scale==0,["sign_correct","mode_correct","passes_with_right_sign"]]=np.nan
    agg.to_csv(ROOT/"rvs_sensitivity.csv",index=False)
    print(agg.to_string(index=False))


if __name__=="__main__":
    main()
