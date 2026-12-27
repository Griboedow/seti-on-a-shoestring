"""Independent direct window masks, phase ranks, injected losses and local checks."""
from pathlib import Path
import hashlib
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def check_inputs():
    verified = 0
    for name in ['inputs.csv','field_inputs.csv']:
        for row in pd.read_csv(ROOT/name).itertuples():
            p = ROOT/'scratch'/row.name
            if p.exists():
                assert hashlib.sha256(p.read_bytes()).hexdigest()==row.sha256, row.name
                verified += 1
    print('Local archive hashes checked:',verified)


def distance(phi):
    return abs(phi-np.round(phi))


def masks(phi,trial,width):
    d = distance(phi[None,:]-trial[:,None])
    return d<=width,abs(d-.25)<=width


def estimate(core,side,dips):
    inside = core.sum(axis=1)
    outside = side.sum(axis=1)
    out = np.full(len(inside),np.nan)
    m = (inside>0)&(outside>0)
    out[m] = ((core&dips).sum(axis=1)[m]/inside[m]-(side&dips).sum(axis=1)[m]/outside[m])
    return out


def evaluate_shifts(phi,width,flux,filters,rng):
    # Enumerate support by brute force using the nearest phase distance.
    grid = np.arange(8192)/8192.
    valid = []
    for trial in np.array_split(grid,32):
        c,s = masks(phi,trial,width)
        valid.extend(trial[c.any(axis=1)&s.any(axis=1)])
    phases = rng.choice(valid,size=4095+512)
    core,side = masks(phi,phases,width)
    null = estimate(core[:4095],side[:4095],flux<=.9)
    sims = []
    for band in ['all','zg','zr']:
        include = np.ones(len(phi),bool) if band=='all' else filters==band
        c,s = core[4095:,include],side[4095:,include]
        sims.append([estimate(c,s,flux[include][None,:]*(1-f*c)<=.9)
                     for f in [0,.05,.1,.2,.4]])
    return null,sims


def audit_rows():
    z = np.load(ROOT/'epochs.npz')
    meta = pd.read_csv(ROOT/'objects.csv')
    ids = meta.tic.values[z['oid']]
    bands = meta.band.values[z['oid']]
    n = pd.read_csv(ROOT/'coverage.csv')
    assert len(n)==89 and n.retained.sum()==len(ids)
    assert n.max_time_error_s.max()<1
    stars = pd.read_csv(ROOT/'stars.csv').set_index(['tic','kind','eclipse'])
    rng = np.random.default_rng(20261227)
    null,sims,obs,fields = [],[],[],[]
    checked = 0
    for r in pd.read_csv(ROOT/'sample.csv').sort_values('tic').itertuples():
        m = ids==r.tic
        flags = z['flags'][m]
        xt = (z['btjd'][m]-r.btjd)/r.period
        far = ((distance(xt)>r.width/r.period)&(distance(xt-r.phase)>r.width2/r.period))
        for kind,keep in [('clean',flags==0),('bit15',flags==32768),
                          ('other',(flags!=0)&(flags!=32768))]:
            if not keep.any():
                continue
            flux = z['flux'][m][keep].astype(float)
            filters = bands[m][keep]
            for name,offset,w in [('primary',0,r.width),('secondary',r.phase,r.width2)]:
                row = stars.loc[r.tic,kind,name]
                x = (xt[keep]-offset)%1
                width = w/(4*r.period)
                core,side = masks(x,np.zeros(1),width)
                dip = flux<=.90
                assert (row.total,row.far,row.far_dips)==(len(flux),far[keep].sum(),(far[keep]&dip).sum())
                assert (row.core,row.side)==(core.sum(),side.sum())
                assert (row.dips,row.side_dips)==((core&dip).sum(),(side&dip).sum())
                effects = []
                for band in ['all','zg','zr']:
                    good = np.ones(len(x),bool) if band=='all' else filters==band
                    effects.append(estimate(core[:,good],side[:,good],dip[good])[0])
                np.testing.assert_allclose(effects,[row.delta_both,row.delta_g,row.delta_r],
                                           equal_nan=True,atol=2.e-10)
                checked += 1
                if kind=='bit15' and name=='primary':
                    if core.any() and len(fields)<12:
                        fields.append((r.tic,flux[np.argmin(distance(x))]))
                    if np.isfinite(effects[0]):
                        p,a = evaluate_shifts(x,width,flux,filters,rng)
                        obs.append(effects)
                        null.append(p)
                        sims.append(a)
    assert checked==len(stars)
    print('Independently checked',checked,'target, flag and eclipse combinations.')
    return np.array(obs),np.mean(null,axis=0),np.array(sims),fields


def audit_decision(obs,shifts,sims):
    row = pd.read_csv(ROOT/'decision.csv').iloc[0]
    value,g,r = np.nanmean(obs,axis=0)
    n = len(obs)
    leave = min(np.delete(obs[:,0],i).mean() for i in range(n))
    rank = (1+np.sum(shifts>=value-1.e-12))/4096
    cutoff = np.percentile(shifts,99)
    np.testing.assert_allclose([n,value,g,r,leave,rank,cutoff],
        [row.n,row['mean'],row.g,row.r,row.delete_min,row['rank'],row.q99],atol=1.e-9)
    assert bool(row.passed)==(rank<=.01 and min(leave,g,r)>0 and n>=15)
    avg = np.nanmean(sims,axis=0)
    worst = np.minimum.reduce([np.delete(sims[:,0],i,axis=0).mean(axis=0) for i in range(n)])
    recovered = (avg[0]>cutoff)&(avg[1]>0)&(avg[2]>0)&(worst>0)&(n>=15)
    np.testing.assert_array_equal(recovered.sum(axis=1),pd.read_csv(ROOT/'recovery.csv').passes)
    print('Phase rank and all 2,560 artificial losses agree.')


def audit_summary():
    table = pd.read_csv(ROOT/'stars.csv')
    for row in pd.read_csv(ROOT/'summary.csv').itertuples():
        data = table[(table.kind==row.kind)&(table.eclipse==row.eclipse)]
        assert len(data)==row.targets
        assert data.total.sum()==row.measurements
        assert data.far.sum()==row.far and data.far_dips.sum()==row.far_dips
        usable = data[(data.core>0)&(data.side>0)]
        assert len(usable)==row.supported
        for key in ['dips','core','side_dips','side']:
            assert getattr(row,key)==usable[key].sum()
        for name in ['both','g','r']:
            y = usable['delta_'+name].dropna()
            assert getattr(row,'n_'+name)==len(y)
            np.testing.assert_allclose(getattr(row,'mean_'+name),y.mean())
    print('All pooled counts and equal-target averages agree.')


def audit_fields(chosen):
    fields = pd.read_csv(ROOT/'fields.csv')
    refs = pd.read_csv(ROOT/'neighbors.csv')
    np.testing.assert_allclose(chosen,fields[['tic','target']].values,rtol=0.,atol=1.e-8)
    for row in fields.itertuples():
        data = refs[refs.tic==row.tic]
        assert len(data)==row.n and (data.expid==row.expid).all()
        if row.n>=3:
            np.testing.assert_allclose(row.target/data.relative.median(),row.corrected)
        else:
            assert pd.isna(row.corrected)
    print('Field sample and same-exposure medians agree.')


if __name__=='__main__':
    check_inputs()
    observed,perms,artificial,selected = audit_rows()
    audit_decision(observed,perms,artificial)
    audit_summary()
    audit_fields(selected)
