"""Injection, refit, competition with the true sample and later testing."""
from run import ROOT,pd,np,sys,light,name,verify,time,hashlib,save
from edges import read_orbit,grid,learn,validate
from eclipse import STEP,sep,Orbit,wrap,scale,Skip
from binaries import real,binary
from types import SimpleNamespace

AMPS=[0.,.001,.003,.01,.03]
CASES=['real','circular','eccentric']

def evaluate(r,t,y,mid,p,edges,others):
    first=t<mid
    a=SimpleNamespace(**learn(t[first],y[first],r,mid))
    out=dict(fit=a.status=='ok',nominated=False,geometry=False,gate=False,accepted=False,recovered=False)
    if a.status!='ok':return out
    rank=1+int(((others.score>a.score)|((others.score==a.score)&(others.tic<a.tic))).sum())
    o=read_orbit(a)
    err=[]
    for j,h,uv in [(a.j,a.wide,edges[0]),(1-a.j,a.narrow,edges[1])]:
        ctr=.5*sum(uv)
        # Match the orientation independently of which eclipse is deeper.
        phase=abs(wrap((o.centre(j)-ctr)/p))
        err.append(abs(h-.5*(uv[1]-uv[0]))/STEP if phase<.1 else np.inf)
    v=validate(t[~first],y[~first],a)
    ok=bool(v['passed'] and rank<=16)
    return dict(fit=True,rank=rank,nominated=rank<=16,gate=a.gate,accepted=ok,
                error_outer=err[0],error_inner=err[1],geometry=max(err)<=1.,recovered=ok and max(err)<=1.)

def test_one(r,original,others,seed):
    rng=np.random.default_rng(seed)
    q=[dict(tic=r.tic,case=case,amp=amp,available=False,fit=False,nominated=False,
            geometry=False,gate=False,accepted=False,recovered=False) for case in CASES for amp in AMPS]
    if not name(r.tic,r.sector)[0].exists():return q
    a,x,m=light(r)
    b,y,_=light(r,True)
    if min(len(x),len(y))<800 or np.median(x)<=0:return q
    try:sigma=scale(a,x/np.median(x))
    except Skip:return q
    t=np.r_[a,b]
    ys=np.r_[x,y]/np.median(x)
    noise=rng.normal(size=len(t))*sigma
    p=r.Per+rng.uniform(-.00005,.00005)
    synth=Orbit(p,m-rng.uniform(0.,p),m,abs(np.cos(np.deg2rad(r.i))),r.rsum,.60)
    pos=rng.random()
    orientation=int(rng.integers(0,2))
    for case in CASES:
        if case=='real' and original.status!='ok':continue
        model=read_orbit(original) if case=='real' else synth
        choices,_=grid(model)
        if not len(choices):continue
        w=sep(choices[int(pos*len(choices))],model.p,model.b)
        if case=='real':
            f=ys
            beam,edges=real(t,model,orientation,w)
        else:
            e=0. if case=='circular' else r.e
            f,beam,edges=binary(t,model,w,e,np.deg2rad(r.Omega))
            if edges is None:continue
            f=f/np.median(f[t<m])+noise
        for row in q:
            if row['case']!=case:continue
            row.update(available=True,**evaluate(r,t,f+beam*row['amp'],m,model.p,edges,others))
    return q

def run():
    verify()
    ids=pd.read_csv(ROOT/'controls.csv')
    data=ids.merge(pd.read_csv(ROOT/'targets.csv'),validate='one_to_one')
    assert len(data)==256
    ranked=pd.read_csv(ROOT/'ranking.csv')
    frozen=ranked.set_index('tic')
    leaders=ranked[ranked.status=='ok'].sort_values(['score','tic'],ascending=[False,True]).head(17)
    tab=[]
    for i,r in enumerate(data.itertuples(),1):
        orig=frozen.loc[r.tic]
        if orig.status!='missing':
            assert hashlib.sha256(name(r.tic,r.sector)[0].read_bytes()).hexdigest()==orig.sha256
        part=test_one(r,orig,leaders[leaders.tic!=r.tic],13875+r.tic)
        tab.extend(part)
        if i%10==0 or i in [1,len(data)]:
            print(time.strftime('%H:%M:%S',time.gmtime()),i,len(data),flush=True)
            save(pd.DataFrame(tab),'scratch/simulated.csv')
    trial=pd.DataFrame(tab)
    cols=['available','fit','geometry','gate','nominated','accepted','recovered']
    summary=trial.groupby(['case','amp'])[cols].sum().reset_index()
    save(trial,'injections.csv')
    save(summary,'power.csv')
    print(summary.to_string(index=False),flush=True)
    verify()

if __name__=='__main__':run()
