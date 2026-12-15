"""Add sinusoidal area changes to a random subset of the original WISE visits."""
from test import np, pd, ROOT, verify, save, samples, evaluate
from rank import fit, R, H, T

def run():
    x = samples()
    top = pd.read_csv(ROOT/'predictions.csv')
    threshold = max(top.gain.min(),0.)
    assert (ROOT/'validation.csv').exists()
    rows = []
    for i,(sid,d) in enumerate(x[~x.source_id.isin(top.source_id)].groupby('source_id')):
        phase = np.random.default_rng([25896,sid]).uniform(0,2*np.pi)
        a,b,ea,eb,y,e,t = d[['f2','f3','e2','e3','f4','e4','mjd']].to_numpy().T
        wave = np.median(a)*(1+np.cos(2*np.pi*(t-t.min())/.31+phase))
        m = np.isfinite(y)
        for temp in (600,1000):
            j = np.flatnonzero(T==temp)[0]
            for pct in (1,3,6):
                signal = pct*.01*wave
                info,c,h = fit(a+signal,b+R[j]*signal,ea,eb)
                found = info['gain']>threshold
                check = evaluate((y+H[j]*signal)[m],e[m],c[m],h[m],[8694,sid],found)
                rows.append(dict(source_id=sid,T=temp,pct=pct,fit_T=info['cool'],gain=info['gain'],
                             above_cut=found,**check))
        if (i+1)%64 == 0:
            print(i+1,flush=True)
    d = pd.DataFrame(rows)
    q = d.groupby(['T','pct']).agg(stars=('source_id','size'),covered=('matched',lambda a:sum(a>=8)),
          above_cut=('above_cut','sum'),passed=('passed','sum')).reset_index()
    print(q.to_string(index=False))
    save(d,'injections.csv.gz')
    save(q,'power.csv')
    verify()

if __name__ == '__main__':
    run()
