"""Numerical ramp checks and visibility templates on pre-specified stars."""
from filters import (HERE,RELAY,KEY,old,np,pd,DAY,paired,original_mask,centers,median,line)
from audit import verify_inputs,write
import sys

AMPS = (0.,-1.,1.,5.)


def selection():
    d = pd.read_csv(HERE/'early.csv')
    top = pd.read_csv(RELAY/'predictions.csv')[KEY].copy()
    top['group'] = 'frozen'
    # Break ties before taking weighted-mask percentiles. The original table
    # carries enough digits to rank quantized geometry energies exactly.
    by_host = (d[d.eligible].sort_values(['weight2','src','dst'],ascending=[False,True,True])
               .drop_duplicates('kic').sort_values(['shift2','kic']).reset_index(drop=True))
    cases = by_host.iloc[[round((len(by_host)-1)*p) for p in [.10,.50,.90]]][KEY].copy()
    cases['group'] = ['p10','p50','p90']
    pairs = pd.concat([top,cases],ignore_index=True).drop_duplicates(KEY)
    return pairs.merge(d[KEY+['shift2','weight2']],on=KEY,validate='one_to_one')


def ramp_check(q,w,p,r,support):
    pre = original_mask(q)
    dt = DAY*(np.arange(len(w))-len(w)//2)
    offset = DAY*(centers(pre)-centers(q.good))
    rows = []
    if not support.any():
        return []
    for sign in (-1,0,1):
        y = 2.+sign*dt
        excess = median(y,pre)-median(y,q.good)
        err = np.max(abs(excess[support]-sign*offset[support]))
        errline = max(np.max(abs((line(y,mask)-y)[support])) for mask in [pre,q.good])
        assert err<1.e-10 and errline<1.e-10
        comp = old.corners(q.t,np.where(support,excess,np.nan),p,r)[0]
        weight = w*np.isfinite(comp[0])
        sums = np.nansum(comp*weight[None,:],axis=1)
        rows.append(dict(sign=sign,weight=weight.sum(),direct=sums[0],contrast=sums@[1.,-1.,-1.,1.],
                         median_error=err,line_error=errline))
    return rows


def run_one(pair,split,truth):
    src,dst = pair.src,pair.dst
    planets = old.PLANETS[old.PLANETS.kepid==pair.kic].set_index('kepoi_name')
    a,b = planets.loc[src],planets.loc[dst]
    key = dict(kic=pair.kic,src=src,dst=dst,group=pair.group,split=split)
    totals = {(amp,name):old.Total() for amp in AMPS for name in ['median','line']}
    checks = []
    for q in old.load(pair.kic,split):
        w = old.visible(old.orbit(q.t,a),old.orbit(q.t,b),b.r_R)
        rot = old.offsets(q)
        base = paired(q)
        support = np.isfinite(base[0])
        checks.extend(ramp_check(q,w,a.koi_period,b.koi_period,support))
        for amp in AMPS:
            data = paired(q,amp*base[2]*w) if amp and support.any() else base
            for name,flux in zip(['median','line'],data[:2]):
                assert np.array_equal(support,np.isfinite(flux))
                c = old.corners(q.t,flux,a.koi_period,b.koi_period)[0]
                totals[amp,name].add(q,w,c,rot)
    rows = []
    for method in ['median','line']:
        start = totals[0.,method]
        base = start.finish()[0]
        assert base['eligible']==truth.eligible
        np.testing.assert_allclose(base['z'],truth[method+'_z'],atol=1.e-8)
        np.testing.assert_allclose(base['direct'],truth[method+'_direct'],atol=1.e-8)
        for amp in AMPS:
            total = totals[amp,method]
            row = total.finish()[0]
            denominator = amp*row['weight2']
            assert abs(row['weight2']-base['weight2'])<1.e-8
            delta = total.num[0]-start.num[0]
            rows.append(dict(**key,method=method,amplitude=amp,eligible=row['eligible'],weight2=row['weight2'],
                        z=row['z'] if row['eligible'] else np.nan,
                        dz=row['z']-base['z'] if row['eligible'] and base['eligible'] else np.nan,
                        rank=row['rank'] if row['eligible'] else np.nan,
                        direct_response=(row['direct']-base['direct'])/denominator if denominator else np.nan,
                        contrast_response=delta/denominator if denominator else np.nan))
    numerical = []
    if checks:
        for sign,t in pd.DataFrame(checks).groupby('sign'):
            wsum = t.weight.sum()
            np.testing.assert_allclose(wsum,truth.weight,atol=1.e-8)
            if wsum>0:
                np.testing.assert_allclose(t.direct.sum()/wsum,sign*truth.ramp_direct,atol=1.e-10)
                np.testing.assert_allclose(t.contrast.sum()/wsum,sign*truth.ramp_contrast,atol=1.e-10)
            numerical.append(dict(**key,slope_per_day=sign,n_quarters=len(t),
                             direct=t.direct.sum()/wsum if wsum else np.nan,
                             contrast=t.contrast.sum()/wsum if wsum else np.nan,
                             max_median_error=t.median_error.max(),max_line_error=t.line_error.max()))
    return rows,numerical


def run(split):
    verify_inputs()
    cases = selection()
    if split=='early':
        write(cases,'examples.csv')
    else:
        assert np.array_equal(pd.read_csv(HERE/'examples.csv')[KEY].values,cases[KEY].values)
    reference = pd.read_csv(HERE/f'{split}.csv').set_index(KEY)
    tests,ramps = [],[]
    for pair in cases.itertuples():
        a,b = run_one(pair,split,reference.loc[(pair.kic,pair.src,pair.dst)])
        tests.extend(a)
        ramps.extend(b)
    df = pd.DataFrame(tests)
    write(df,f'{split}_injections.csv')
    write(pd.DataFrame(ramps),f'{split}_ramps.csv')
    print(split,len(cases),'directions')
    print(df[df.amplitude!=0].groupby(['method','amplitude'])[
        ['direct_response','contrast_response','dz']].median().round(4))


if __name__=='__main__':
    assert len(sys.argv)==2 and sys.argv[1] in ['early','late']
    run(sys.argv[1])
