"""Recompute eclipse matches and phase ranks by direct grouping on saved rows."""
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.time import Time

ROOT=Path(__file__).resolve().parent
T=pd.read_csv(ROOT/'targets.csv').set_index('key_id')
assert T.groupby('group').size().to_dict()=={'FA':98,'FP':1355}


def model():
    data=pd.read_csv(ROOT/'nearby.csv').merge(T.reset_index(),on='key_id',suffixes=('_g','_t'))
    saved=pd.read_csv(ROOT/'pairs.csv')
    assert (data[['key_id','source_id']]==saved[['key_id','source_id']]).all().all()
    # Direct haversine and a time conversion in two steps.
    x,y,a,b=np.deg2rad([data.ra_g,data.dec_g,data.ra_t,data.dec_t])
    half=np.sin((y-b)/2)**2+np.cos(y)*np.cos(b)*np.sin((x-a)/2)**2
    sep=7200*np.rad2deg(np.arcsin(np.sqrt(half)))
    assert np.max(abs(sep-data.arcsec))<1e-6 and np.max(sep)<=120
    dt=data.epoch-Time(data.reference_time.to_numpy()+2455197.5,scale='tcb',format='jd').tdb.jd
    # Compare against a literal list of alternatives with no fitted offset.
    ok=np.zeros(len(data),dtype=bool)
    for k in [.5,1,2]:
        expected=data.period*k
        ok|=(abs(1/data.frequency-expected)<=expected*.0005).to_numpy()
    ok&=(data.frequency_error>0)&(data.frequency_error*abs(dt)<=.05)&(data.period>0)
    def hits(turn):
        mask=np.zeros(len(data),dtype=bool)
        for e in [data.derived_primary_ecl_phase,data.derived_secondary_ecl_phase]:
            z=turn-e
            mask|=(abs(z-np.rint(z))<=.05).to_numpy()
        return ok&mask
    turn=data.frequency*dt
    assert np.array_equal(hits(turn),saved.passed)
    assert np.array_equal(hits(turn+.25*data.period*data.frequency),saved.quarter)
    rotations=pd.read_csv(ROOT/'rotations.csv')
    for j in range(1,257):
        a=data[hits(turn+j/257)].groupby('group').key_id.nunique()
        rows=rotations[np.isclose(rotations.offset,j/257)]
        assert len(rows)==2
        for r in rows.itertuples():
            assert a.get(r.group,0)==r.hits
    print('Independent positions, eclipse phases, aliases and 256 phase controls agree.')


def group_mean(turn,loss,width,phase):
    y=turn-phase
    cycle=np.round(y)
    take=abs(y-cycle)<=width*.5
    k,inv,counts=np.unique(cycle[take],return_inverse=True,return_counts=True)
    if len(k)<3:
        return None
    return np.bincount(inv,weights=loss[take])/counts


def check_epoch():
    s=pd.read_csv(ROOT/'scores.csv')
    epochs=pd.read_csv(ROOT/'epochs.csv.gz')
    assert len(epochs)==pd.read_csv(ROOT/'batches.csv').rows.sum()
    assert not epochs.duplicated(['source_id','transit_id']).any()
    assert s.groupby('choice').size().to_dict()=={'primary':84,'static':91}
    inj=pd.read_csv(ROOT/'injected.csv')
    cases=s.drop_duplicates(['key_id','source_id'])
    for row in cases.itertuples():
        r=T.loc[row.key_id]
        d=epochs[epochs.source_id==row.source_id]
        z=d[['g_flux','bp_flux','rp_flux']].values
        keep=(np.isfinite(z)&(z>0)).all(axis=1)&np.isfinite(d.g_obs_time)
        keep&=(d.transit_acq_flags%16==0)
        clear=(d.filter(regex='^flag').to_numpy(dtype=int)&298)==0
        keep&=(clear[:,:9].sum(axis=1)>=5)&clear[:,9]&clear[:,10]
        assert keep.sum()==row.quality and row.n==len(d)
        if not keep.any():
            continue
        times=Time(d.g_obs_time[keep].to_numpy()+2455197.5,format='jd',scale='tcb')
        turn=(times.tdb.jd-r.epoch)/r.period
        accept=r.epoch_err**2+(turn*r.period_err)**2 <= (r.hours/48)**2
        assert accept.sum()==row.timed
        if row.quality<20 or row.timed<3:
            assert not row.support
            continue
        turn=turn[accept]
        z=z[keep][accept]
        loss=1-z/np.median(z,axis=0)
        width=r.hours/r.period/24
        direct=[group_mean(turn,loss[:,0],width,p/2000) for p in range(2000)]
        a=[np.mean(l) for l in direct if l is not None]
        assert row.trials==len(a)
        assert row.support==(len(a)>=201 and direct[0] is not None)
        if row.support:
            b=direct[0]
            rank=np.count_nonzero(np.array(a)>=np.mean(b)-1e-13)/len(a)
            np.testing.assert_allclose(row.rank,rank)
            v=[np.mean(group_mean(turn,q,width,0)) for q in loss.T]
            np.testing.assert_allclose(v,[row.g,row.bp,row.rp],atol=1e-9)
            worst=min(np.mean(np.delete(b,i)) for i in range(len(b)))
            np.testing.assert_allclose(worst,row.min_delete,atol=1e-9)
            signs=worst>0 and min(v[1:])>0
            assert row.strict==(signs and rank<=.05/98)
            assert row.nominal==(signs and rank<=.05)
    assert (inj.strict<=inj.nominal).all() and (inj.nominal<=inj.coverage).all()
    assert (inj.coverage<=inj.trials).all() and (inj.trials==64).all()
    print('All independent quality cuts, predicted G ranks, signs and time windows agree.')


if __name__=='__main__':
    model()
    check_epoch()
