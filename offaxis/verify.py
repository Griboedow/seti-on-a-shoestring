"""Recount off-aperture forecasts and projection residuals without raw downloads."""
import numpy as np
import pandas as pd
from camera import ROOT, triggers, image
from repeat import predict, validation
from joint import targets


def verify():
    pos = np.array([[0,0],[1,1],[0,2],[0,3]])
    _,keep = triggers(np.array([[6,3,0,0],[6,0,3,0],[6,0,0,0]]),pos)
    assert keep.tolist()==[True,False,False]
    big = np.array([(x,y) for x in range(-10,11) for y in range(-10,11)])
    np.testing.assert_allclose(image(big,np.array([[0,0],[.5,.5]])).sum(axis=1),1.,atol=1e-10)
    cov = pd.concat([pd.read_csv(ROOT/f'{stage}_coverage.csv') for stage in ('early','late')])
    fields = pd.read_csv(ROOT/'fields.csv')
    assert len(cov)==(fields.status=='ok').sum()
    assert not cov.duplicated(['kepid','quarter']).any()
    early,late = [pd.read_csv(ROOT/f'{stage}_images.csv.gz') for stage in ('early','late')]
    assert set(early.roll).isdisjoint(set(late.roll))
    images = pd.concat([early,late])
    radial = np.hypot(images.east,images.north)
    assert np.all((radial>=6)&(radial<=24)&(images.coverage>=.55))
    assert len(images)==cov.up_hits.sum()+cov.down_hits.sum()
    assert images.restored.sum()==cov.up_restored.sum()+cov.down_restored.sum()
    assert images[['kepid','cadence']].duplicated().sum()==0
    forecasts = predict(early)
    assert forecasts.to_csv(index=False,float_format='%.12g')==(ROOT/'forecast.csv').read_text()
    result = validation(forecasts,late)
    assert result.to_csv(index=False,float_format='%.12g')==(ROOT/'validation.csv').read_text()
    # Independently enumerate qualifying early pairs with ordinary loops.
    for k,g in early.groupby('kepid'):
        candidates = []
        for a in g[g.roll==0].itertuples():
            for b in g[g.roll==1].itertuples():
                if (a.channel!=b.channel and np.hypot(a.east-b.east,a.north-b.north)<=1.6
                        and 1/1.4<=a.amplitude/b.amplitude<=1.4):
                    candidates.append((-min(a.score,b.score),a.cadence,b.cadence))
        chosen = forecasts[(forecasts.kepid==k)&(forecasts.frame=='sky')]
        assert bool(len(chosen))==bool(candidates)
        if candidates:
            r = chosen.iloc[0]
            assert min(candidates)==(-r.weak,r.cad0,r.cad1) and len(candidates)==r.pairs
    px = pd.read_csv(ROOT/'pixels.csv')
    joint = pd.read_csv(ROOT/'joint.csv')
    for t in targets().itertuples():
        assert len({t.ch0,t.ch1,t.ch2,t.ch3})==4
        for j in range(4):
            i = images[(images.kepid==t.kepid)&(images.cadence==getattr(t,f'cad{j}'))].iloc[0]
            assert i.roll==j and np.hypot(i.east-t.east,i.north-t.north)<=1.6
            assert 1/1.4<=i.amplitude/t.amplitude<=1.4
        p = px[px.kepid==t.kepid]
        j = joint[(joint.kepid==t.kepid)&(joint.model=='round')].iloc[0]
        np.testing.assert_allclose(((p.actual-p.predicted)/p.noise),p.residual,atol=1e-6)
        np.testing.assert_allclose((p[p.optimal==0].residual**2).sum(),j.loss)
        y = p[p.optimal==1]
        est = np.linalg.norm(y.predicted/y.noise)
        meas = (y.actual*y.predicted/y.noise**2).sum()/est
        np.testing.assert_allclose([est,meas,meas-est],[j.expected,j.measured,j.discrepancy])
    sim = pd.read_csv(ROOT/'trials.csv.gz')
    assert np.all(sim.selected<=sim.matched) and np.all(sim.matched<=sim.all_hits)
    recovery = pd.read_csv(ROOT/'recovery.csv').set_index(['profile','level'])
    sums = sim.groupby(['profile','level'])[list(recovery.columns[1:])].sum()
    np.testing.assert_array_equal(sums,recovery.iloc[:,1:])
    print('Checked grid normalization, pair search, two later rolls, spill and recovery counts.')


if __name__=='__main__':
    verify()
