"""Add an unresolved carrier in local noise units and repeat the complete selection."""
from score import (np,pd,ROOT,sky,save,inputs,verify,spectrum,scale,values,controls,grid,select,early,late)

def response(s,f):
    """Truncated squared sinc in each row averaged over nine intrarow times."""
    centre=s.indices(f).ravel()
    offsets=np.arange(-9,10)
    j=np.rint(centre).astype(int)[:,None]+offsets
    slope=np.gradient(centre)
    at=centre[:,None]+slope[:,None]*(np.arange(-4.,5.)/9.)
    kernel=np.mean(np.sinc(j[:,:,None]-at[:,None,:])**2,axis=2)
    return (np.arange(len(centre))[:,None],j),kernel/kernel.sum(1,keepdims=True)

def evaluate(r,specs,n=32):
    rng=np.random.default_rng([78291,int(r.hip)])
    freq=grid(r)
    ctrl=values(specs,controls(r))
    c,s=scale(ctrl)
    reference=(ctrl-c)/s
    scores=(values(specs[:4],freq)-c[:6])/s[:6]
    for trial,truth in enumerate(rng.uniform(freq[0],freq[-1],n)):
        local=np.where(abs(freq-truth)<48.)[0]
        effects=[response(v,truth) for v in specs[::2]]
        for level in (.5,1.,2.,4.):
            for v,(j,y) in zip(specs[::2],effects):v.values[j]+=level*y
            a=scores.copy()
            a[:,local]=(values(specs[:4],freq[local])-c[:6])/s[:6]
            i=select(a)
            x=a[:,i]
            y=((values(specs[4:],freq[i:i+1])-c[6:])/s[6:])[:,0]
            accepted=late(y,reference[6:])['passed_late']
            err=freq[i]-truth
            located=abs(err)<3.
            yield dict(hip=int(r.hip),trial=trial,level=level,truth=truth,error_hz=err,
                       located=located,nominated=bool(early(x) and located),
                       passed=bool(early(x) and located and accepted))
            for v,(j,w) in zip(specs[::2],effects):v.values[j]-=level*w

def run():
    verify()
    assert (ROOT/'validation.csv').is_file()
    stars=sky.catalog()
    table=pd.concat([inputs('early'),inputs('late')])
    results=[]
    for hip,g in table.groupby('hip',sort=False):
        specs=[spectrum(z,stars.loc[hip]) for z in g.sort_values('part').itertuples()]
        results.extend(evaluate(g.iloc[0],specs))
        print(hip,flush=True)
    d=pd.DataFrame(results)
    a=d.groupby('level').agg(trials=('hip','size'),located=('located','sum'),
                  nominated=('nominated','sum'),passed=('passed','sum')).reset_index()
    verify()
    save(d,'injections.csv')
    save(a,'power.csv')
    print(a.to_string(index=False))
if __name__=='__main__':run()
