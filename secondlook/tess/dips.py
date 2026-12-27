"""Fixed-phase test on Gaia transits with a separate ephemeris uncertainty cut."""
from point import ROOT, BITS, pd, np, Time
from scipy.sparse import csr_matrix

N=2000
ALPHA=.05/98
PHASES=64


def accepted(d):
    flags=d[[f'flag{i}' for i in range(1,12)]].to_numpy(dtype=np.int64)
    clear=(flags & BITS)==0
    flux=d[['g_flux','bp_flux','rp_flux']].values
    use=(np.isfinite(flux)&(flux>0)).all(axis=1)&np.isfinite(d.g_obs_time.values)
    use &= (d.transit_acq_flags.to_numpy(dtype=np.int64)&15)==0
    use &= (clear[:,:9].sum(axis=1)>=5)&clear[:,9:].all(axis=1)
    return d[use]


def weights(turns,width,offset):
    # Each absolute bin is a physical cycle and one of N alternative epochs.
    # A cycle with multiple observations still has unit total weight.
    lo=np.ceil((turns-offset-width/2)*N).astype(int)
    hi=np.floor((turns-offset+width/2)*N).astype(int)
    size=hi-lo+1
    col=np.repeat(np.arange(len(turns)),size)
    bins=np.repeat(lo-np.cumsum(size)+size,size)+np.arange(size.sum())
    distinct,idx,counts=np.unique(bins,return_inverse=True,return_counts=True)
    n=np.bincount(distinct%N,minlength=N)
    w=1/(n[bins%N]*counts[idx])
    return csr_matrix((w,(bins%N,col)),shape=(N,len(turns))),n


def center(turns,width,phase):
    k=np.rint(turns-phase)
    keep=np.abs(turns-phase-k)<=width/2
    cyc,inv,counts=np.unique(k[keep],return_inverse=True,return_counts=True)
    return keep,inv,counts


def test(kernel,n,turns,width,j,phase,flux,depth):
    take,rev,counts=center(turns,width,phase)
    assert n[j]==len(counts)
    valid=n>=3
    trials=int(valid.sum())
    support=bool(valid[j] and trials>=201)
    result=dict(cycles=len(counts),visits=int(take.sum()),trials=trials,support=support,
                nominal=False,strict=False)
    if not support:
        return result
    v=flux.copy()
    v[take]*=1-depth
    losses=1-v/np.median(v,axis=0)
    scores=kernel@losses[:,0]
    by_cycle=np.array([np.bincount(rev,weights=w[take])/counts for w in losses.T]).T
    mean=by_cycle.mean(axis=0)
    np.testing.assert_allclose(scores[j],mean[0],atol=2e-13)
    # A tie, including an identical set of visits, always counts against a hit.
    rank=np.count_nonzero(valid&(scores>=scores[j]-1e-13))/trials
    leave=(by_cycle[:,0].sum()-by_cycle[:,0].max())/(len(counts)-1)
    signs=(leave>0)&(mean[1]>0)&(mean[2]>0)
    result.update(g=mean[0],bp=mean[1],rp=mean[2],min_delete=leave,rank=rank,
                  nominal=bool(signs and rank<=.05),strict=bool(signs and rank<=ALPHA))
    return result


def estimate(r,d):
    summary=dict(key_id=r.key_id,source_id=r.source_id,toi=r.toi,n=len(d),timed=0,
                 support=False,nominal=False,strict=False)
    data=accepted(d)
    summary['quality']=len(data)
    if len(data):
        t=Time(2455197.5,data.g_obs_time.to_numpy(),scale='tcb',format='jd').tdb.jd
        x=(t-r.epoch)/r.period
        cut=np.hypot(r.epoch_err,x*r.period_err)<=r.hours/48
        summary['timed']=int(cut.sum())
    depth={'catalog':r.ppm*1.e-6,'five_percent':.05}
    power={label:dict(coverage=0,nominal=0,strict=0) for label in depth}
    if len(data)>=20 and cut.sum()>=3:
        flux=data[['g_flux','bp_flux','rp_flux']].to_numpy()[cut]
        x=x[cut]
        width=r.hours/(24*r.period)
        assert 0<width<1
        # The 64 origins reduce to four distinct 2,000-point grids.
        for start in range(4):
            kernel,n=weights(x,width,start/64)
            for k in range(16):
                phase=start/64+k/16
                j=125*k
                if phase==0:
                    summary.update(test(kernel,n,x,width,j,phase,flux,0))
                for label,step in depth.items():
                    result=test(kernel,n,x,width,j,phase,flux,step)
                    power[label]['coverage']+=int(result['support'])
                    for gate in ['nominal','strict']:
                        power[label][gate]+=int(result[gate])
    return summary, [dict(key_id=r.key_id,source_id=r.source_id,model=k,trials=PHASES,**a)
                     for k,a in power.items()]


def score(d):
    t=pd.read_csv(ROOT/'targets.csv')
    links=pd.concat([pd.read_csv(ROOT/'selection.csv').assign(choice='primary'),
                     pd.read_csv(ROOT/'static.csv').assign(choice='static')])
    fit=links[['key_id','source_id']].drop_duplicates().merge(t,on='key_id')
    observed,inj=[],[]
    for r in fit.itertuples():
        a,b=estimate(r,d[d.source_id==r.source_id])
        observed.append(a)
        inj.extend(b)
    key=['key_id','source_id']
    s=links[key+['choice','neighbors','discrepant']].merge(pd.DataFrame(observed),on=key)
    s['same_star']=s.groupby(key).choice.transform('size')==2
    s['lead']=s.same_star & s.groupby(key).strict.transform('all') & (
        s.groupby(key).neighbors.transform('max')==1) & ~s.discrepant
    power=links[key+['choice']].merge(pd.DataFrame(inj),on=key)
    return s,power


if __name__=='__main__':
    d=pd.read_csv(ROOT/'epochs.csv.gz')
    s,power=score(d)
    s.to_csv(ROOT/'scores.csv',index=False,float_format='%.12g')
    power.to_csv(ROOT/'injected.csv',index=False)
    print(s.groupby('choice')[['timed','quality','support','nominal','strict','lead']].sum())
    if 'rank' in s:
        print(s[s.choice=='primary'].nsmallest(6,'rank')[['toi','support','cycles','trials','rank','g','bp','rp']])
    print(power.groupby(['choice','model'])[['coverage','nominal','strict','trials']].sum())
