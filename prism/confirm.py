"""Test the exact HARPS spacings and phases on independent ESPRESSO spectra."""
from retrieve import local,ROOT,SCR,np,pd,sys,time,json,datetime,timezone
import search as cs
from recover import add
import frame_check as frames

def load(group):
    m=[]
    y=[]
    for r in group.itertuples():
        p=local(r)
        a=json.loads(p.with_suffix('.json').read_text())
        assert a['host']==r.hostname and a['dp_id']==r.dp_id
        m.append(a)
        with np.load(p) as g:
            flux=np.interp(cs.st.WAVE,g['wave'],g['flux'],left=np.nan,right=np.nan)
        y.append(flux.astype('f4'))
    return np.array(y),pd.DataFrame(m)

def controls(group):
    # Reuse the original independent checks with the ESPRESSO cache path.
    frames.path=local
    v,arr=frames.extract(group)
    rows=[]
    for name,y in arr.items():
        assert len(y)>=10
        a=frames.alignment(y,v)
        z=dict(zip(frames.GRID,a))
        rows.append(dict(host=group.hostname.iloc[0],band=name,n=len(y),available=len(group),span=np.ptp(v),
                    best=frames.GRID[a.argmax()],peak=a.max(),reversed=z[-1.],fixed=z[0.],earth=z[1.]))
    return rows

def trial(x,p,y,m,amp,seed,split='all'):
    v,r,s=cs.st.orbit(p,m)
    b=m.berv.to_numpy()
    spec=cs.spectra(add(y,v,r,s,x.spacing_GHz,x.phi,amp),r,s)
    z,scale=cs.stacked(zip(spec,v))
    k=int(x.q-cs.Q[0])
    order=np.argsort(np.random.default_rng(seed).random((19999,len(v))),axis=1)
    d=cs.check(spec,v,b,z,scale,k,x.phi,order)
    d.pop('adjusted_48')
    d.pop('passed')
    a=cs.aligned(spec,v,x.q,x.phi,scale[:,k]).diagonal(axis1=1,axis2=2)
    sub=(a.sum(axis=1,keepdims=True)-a)*np.sqrt(len(v)/(len(v)-1))
    omit=np.min(sub,axis=0)
    # This diagnostic holds the fitted stellar template and delay scales fixed.
    d.update(omission_low=omit.min(),omission_high=omit.max())
    corrected=min(1.,3*max(d['p_delay'],d['p_velocity']))
    pass_all=corrected<=.05 and d['minimum']>0 and d['beats_controls'] and len(m)>=30
    info=dict(planet=x.planet,amplitude=amp,split=split,n=len(m),**d,adjusted_3=corrected,passed=pass_all)
    samples=pd.DataFrame(dict(planet=x.planet,id=m.dp_id,bjd=m.bjd,velocity=v,berv=b,blue=a[0],
       red=a[1],omission_minimum=omit))
    return info,samples

def run():
    assert json.loads(cs.LOCK.read_text())==cs.fingerprints()
    while not (ROOT/'manifest.csv').exists():
        if '--watch' not in sys.argv:raise RuntimeError('Run retrieve.py first')
        if datetime.now(timezone.utc)>=datetime(2026,12,16,0,10,tzinfo=timezone.utc):return
        time.sleep(120)
    manifest=pd.read_csv(ROOT/'manifest.csv')
    sel=pd.read_csv(ROOT/'selection.csv')
    pr=pd.read_csv(ROOT/'predictions.csv')
    primary=pd.read_csv(cs.PRED)
    assert len(pr)==3 and len(sel)==167 and sel.dp_id.is_unique and manifest.dp_id.is_unique
    planets={p.pl_name:p for p,model in cs.tracks() if model=='circular'}
    checks=[]
    samples=[]
    control=[]
    benchmark=[]
    for i,x in enumerate(pr.itertuples()):
        prev=primary[(primary.planet==x.planet)&(primary.model==x.model)&(primary['rank']==x.rank)].iloc[0]
        assert prev.q==x.q and abs(prev.phi-x.phi)<1.e-12 and x.model=='circular'
        group=sel[(sel.hostname==x.host)&sel.dp_id.isin(manifest.dp_id)].sort_values('t_min')
        assert not group.night.duplicated().any()
        if len(group)<30:
            checks.append(dict(planet=x.planet,n=len(group),split='all',amplitude=0.,passed=False))
            continue
        p=planets[x.planet]
        y,m=load(group)
        control.extend(controls(group))
        seed=411934+i
        for split,ix in zip(['all','early','late'],[np.arange(len(m)),*np.array_split(np.arange(len(m)),2)]):
            d,n=trial(x,p,y[ix],m.iloc[ix].reset_index(drop=True),0.,seed,split)
            if split=='all':samples.append(n)
            checks.append(d)
            print(datetime.now(timezone.utc),x.planet,split,d['minimum'],d['adjusted_3'],d['passed'],flush=True)
        for amp in [.0001,.0003,.0005,.001,.002,.003,.005,.01,.03]:
            d,_=trial(x,p,y,m,amp,seed)
            benchmark.append(d)
            print(datetime.now(timezone.utc),x.planet,amp,d['minimum'],d['adjusted_3'],d['passed'],flush=True)
    pd.DataFrame(checks).to_csv(ROOT/'checked.csv',index=False)
    pd.concat(samples).to_csv(ROOT/'nightly.csv',index=False)
    pd.DataFrame(control).to_csv(ROOT/'frame_checks.csv',index=False)
    pd.DataFrame(benchmark).to_csv(ROOT/'injections.csv',index=False)

if __name__=='__main__':run()
