"""One fixed forecast per available W4 scan. Fit only a constant offset."""
from rank import np, pd, ROOT, load, save, verify, DTYPE

def gain(y,e,c,h):
    w = e**-2
    def cost(u):
        z = u - np.sum(w*u,axis=-1,keepdims=True)/w.sum()
        return np.sum(w*z*z,axis=-1)
    base = cost(y)
    cold = cost(y-c)
    hot = cost(y-h)
    return base-cold,hot-cold

def evaluate(y,e,c,h,seed,eligible,always=False):
    out = dict(matched=len(y),gain_flat=np.nan,gain_hot=np.nan,p=np.nan,passed=False)
    if len(y)<8:
        return out
    a,b = gain(y,e,c,h)
    score = min(a,b)
    out.update(gain_flat=a,gain_hot=b)
    if always or (eligible and score>=16):
        rng = np.random.default_rng(seed)
        at_least = 0
        for start in range(0,16383,1024):
            size = min(1024,16383-start)
            idx = rng.permuted(np.broadcast_to(np.arange(len(y)),(size,len(y))),axis=1)
            u,v = gain(y,e,c[idx],h[idx])
            at_least += np.count_nonzero(np.minimum(u,v)>=score)
        p = (1+at_least)/16384
        out.update(p=p,passed=bool(eligible and score>=16 and 12*p<=.05))
    return out

def samples():
    verify()
    early = pd.read_csv(ROOT/'forecasts.csv',dtype=DTYPE)
    late = load(late=True)
    return early.merge(late[['source_id','scan_id','mjd','f4','e4']],on=['source_id','scan_id'],
                       how='left',suffixes=('','_four'),validate='one_to_one')

def run():
    x = samples()
    top = pd.read_csv(ROOT/'predictions.csv')
    ctrl = pd.read_csv(ROOT/'controls.csv')
    rows = []
    for i,r in enumerate(pd.concat([top,ctrl]).itertuples()):
        d = x[(x.source_id==r.source_id)&x.f4.notna()]
        assert (abs(d.mjd-d.mjd_four)<.001).all()
        answer = evaluate(*d[['f4','e4','cool4','hot4']].to_numpy().T,
                          [8694,r.source_id],r.gain>0,i<12)
        rows.append(dict(source_id=r.source_id,primary=i<12,early_gain=r.gain,**answer))
    result = pd.DataFrame(rows)
    print(result.head(12).to_string(index=False))
    print(result.groupby('primary').agg(covered=('matched',lambda a:sum(a>=8)),passed=('passed','sum')))
    save(result,'validation.csv')
    save(x[x.source_id.isin(top.source_id)],'scans.csv')
    verify()

if __name__ == '__main__':
    run()
