"""Recompute the paired test and isolate excursions on a changing baseline."""
import numpy as np
import pandas as pd
from fetch import ROOT, targets
from measure import Series, baseline


def tables(kind):
    return pd.concat([pd.read_csv(ROOT/f'{stage}_{kind}.csv').assign(stage=stage)
                      for stage in ['first','later']],ignore_index=True)


def check():
    e = tables('peaks')
    x = tables('shifts')
    a = e[e.supported.notna()].copy()
    z = a[[f'z{i}' for i in range(6)]].to_numpy()
    np.testing.assert_allclose(np.minimum(z[:,1:],z[:,:-1]).max(axis=1), a.pair)
    np.testing.assert_allclose(a.fast_excess/a.excess,a.ratio)
    ok = a.ratio.between(.5,2)&(a.pair>=4)&(a.zb<5)
    assert np.array_equal(ok,a.supported)
    assert (e.z>=8).all() and (e.excess>=.003).all()
    assert len(x)==len(e)*7
    assert np.array_equal(x[x.hour==0].supported,e.supported.fillna(0))
    assert np.array_equal(x[x.hour==0].covered,e.supported.notna())
    r = tables('recovery')
    assert (r.trials>=r.covered).all() and (r.covered>=r.triggered).all() and (r.triggered>=r.recovered).all()
    print('Checked',len(e),'peaks and',len(x),'matched or displaced clock comparisons.')


def inspect():
    """Compare the same peak to either wing of the original window alone."""
    e = tables('peaks')
    rows = []
    for phase,a,b in targets():
        s = Series(b)
        for r in e[(e.sector==b.sector)&(e.tic==b.archive_tic)].itertuples():
            i,ok = s.ix(r.cadence)
            assert ok
            ix = baseline(s,i)
            assert np.isclose(r.excess,r.sign*(s.flux[i]/np.median(s.flux[ix])-1))
            row = dict(tic=r.tic,sector=r.sector,cadence=r.cadence,sign=r.sign,
                       quality=r.quality,supported=r.supported,z=r.z)
            for label,idx in [('before',ix[ix<i]),('after',ix[ix>i])]:
                base = np.median(s.flux[idx]) if len(idx)>=8 else np.nan
                value = r.sign*(s.flux[i]-base)
                row[label] = value/s.s
                row['pass_'+label] = int((value>=8*s.s) and (value>=.003*base))
            rows.append(row)
    data = pd.DataFrame(rows)
    data['both'] = data.pass_before*data.pass_after
    data.to_csv(ROOT/'wings.csv',index=False,float_format='%.11g')
    print(data[data.supported==1].groupby(['quality','sign']).both.agg(['size','sum']))
    print(data[(data.supported==1)&(data.sign==-1)][['tic','sector','cadence','before','after']])
    print(tables('coverage').groupby('stage')[['usable','flagged']].sum())
    print(tables('recovery').groupby(['amplitude','tau'])[['trials','covered','triggered','recovered']].sum())


if __name__=='__main__':
    check()
    inspect()
