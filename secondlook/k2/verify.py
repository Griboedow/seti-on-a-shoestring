"""Reproduce the sky matches and ground test offline from the compact tables."""
from pathlib import Path
from math import erfc,sqrt
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

ROOT = Path(__file__).resolve().parent
k = pd.read_csv(ROOT/'k2.csv.gz').set_index('rowid')
g = pd.read_csv(ROOT/'gaia.csv').set_index('source_id')
p = pd.read_csv(ROOT/'pairs.csv')
assert g.index.is_unique and k.index.is_unique and len(k)==27966
assert k.training_label.value_counts().to_dict()=={'J':25170,'E':1773,'C':1023}
assert set(p.source_id)==set(g.index)
bands = .2452/np.array([4,3,2,1,.5,1/3,.25,.2,1/6,1/7,.125])
near = np.any((k.tce_period.values[:,None]>=.99*bands)&(k.tce_period.values[:,None]<=1.01*bands),axis=1)
assert np.all(near==k.roll) and sum(k.roll & (k.training_label=='J'))==2902


def xyz(t,off=0):
    a,d = np.deg2rad(t.ra),np.deg2rad(t.dec+off/60)
    return np.column_stack((np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)))


# Search again using chord distance. Only catalog rows inside at least one
# original or shifted cone are stored. Completeness requires the live archive.
records = {}
r = xyz(g)
for shift in [0,2]:
    q = xyz(k,shift)
    hits = cKDTree(q).sparse_distance_matrix(cKDTree(r),2*np.sin(np.deg2rad(30/7200)),output_type='dict')
    for (i,j),length in hits.items():
        records[k.index[i],g.index[j],shift] = np.rad2deg(2*np.arcsin(length/2))*3600
assert len(records)==len(p)
for row in p.itertuples():
    arc = records.pop((row.rowid,row.source_id,row.north))
    assert abs(arc-row.arcsec)<1.e-6
    a = k.loc[row.rowid]
    b = g.loc[row.source_id]
    assert a.epicid==row.epicid and a.training_label==row.training_label and a.roll==row.roll
    # Invert IAU 2006 B3, TDB = TCB - L_B (TCB - T0) + TDB0.
    lb = 1.550519768e-8
    dt = (a.tce_time0bk-364.5+lb*(2455197.5-2443144.5003725)+.0000655/86400)/(1-lb)-b.reference_time
    f = b.frequency
    rel = min([((1-lb)/(a.tce_period*s*f)-1,s) for s in [.5,1,2]],key=lambda t:abs(t[0]))
    assert row.ratio==rel[1] and abs(row.relerr-rel[0])<1.e-10
    for extra,name in [(0,'pred'),(.25,'quarter')]:
        errors = []
        for eclipse in ['primary','secondary']:
            delta = dt*f+extra-b[f'derived_{eclipse}_ecl_phase']
            if np.isfinite(delta):
                errors.append((abs(delta-round(delta)),eclipse))
        distance,which = min(errors,default=(np.nan,'primary'))
        assert np.isclose(distance,getattr(row,name+'_error'),atol=1.e-8,rtol=0,equal_nan=True)
        assert (distance<=.05 and abs(rel[0])<=.0005)==getattr(row,name)
        if not extra:
            assert which==row.eclipse
print('K2 labels, cone geometry, periods, absolute phases and shifted matches verified.')

chosen = {}
quota = {'J':25,True:5,False:5}
for t in p[p.pred & (p.north==0)].sort_values(['roll','arcsec','source_id','rowid'],
                                              ascending=[False,True,True,True]).itertuples():
    if t.source_id in chosen:
        continue
    if t.training_label=='E' and t.arcsec<=2 and 13<=g.loc[t.source_id,'g_median']<=17:
        key = t.roll
    elif t.training_label=='J':
        key = 'J'
    else:
        continue
    if quota[key]>0:
        quota[key] -= 1
        chosen[t.source_id] = t.rowid
ground = pd.read_csv(ROOT/'ground.csv').set_index('source_id')
assert ground.rowid.to_dict()==chosen
obs = pd.read_csv(ROOT/'photometry.csv.gz')
assert set(obs.source_id).issubset(chosen)
limit = .05/max(1,sum(ground.label=='J'))
assert np.allclose(limit,ground.threshold)
assert np.allclose(obs.mag-obs.groupby('oid').mag.transform('median'),obs.dm,atol=1.e-10)


def score(turns,year,mags,drift,add):
    # Independently group by dates and use the tie-corrected normal rank tail.
    distance = np.abs(turns-np.rint(turns))
    with_dip = distance<=.05
    at_side = (distance>=.2)&(distance<=.30)
    def daily(mask):
        z,idx,count = np.unique(year[mask],return_inverse=True,return_counts=True)
        return z,np.bincount(idx,weights=mags[mask])/count
    x,a = daily(with_dip)
    y,b = daily(at_side)
    a += add
    m,n = len(a),len(b)
    if not m or not n:
        return np.nan,False,False
    pool = np.r_[a,b]
    _,counts = np.unique(pool,return_counts=True)
    total = m+n
    var = m*n/12*(total+1-(counts**3-counts).sum()/(total*(total-1)))
    ordered = np.sort(b)
    wins = (np.searchsorted(ordered,a)+np.searchsorted(ordered,a,side='right')).sum()/2
    tail = .5*erfc((wins-.5-m*n/2)/sqrt(2*var)) if var>0 else 1.
    left,right = x<59842,y<59842
    ok = drift<=.05 and min(m,n)>=8 and 4<=left.sum()<=m-4 and 0<right.sum()<n
    good = ok and tail<=limit and a[left].mean()>b[right].mean() and a[~left].mean()>b[~right].mean()
    return tail,ok,good


for source,target in ground.iterrows():
    d = obs[obs.source_id==source]
    assert len(d)==target.n
    if not len(d):
        assert not target.passed and target.recovered==0
        continue
    r = p[(p.rowid==target.rowid)&(p.source_id==source)&(p.north==0)].iloc[0]
    b = g.loc[source]
    drift = abs(d.dt.max())*b.frequency_error
    assert np.isclose(drift,target.drift,equal_nan=True)
    turns = d.dt.to_numpy()*b.frequency-b[f'derived_{r.eclipse}_ecl_phase']
    def trial(s,added):
        return score(turns-s,d.mjd.values.astype(int),d.dm.values,drift,added)
    for s,prob,ok in [(0,target.p,target.passed),(.25,target.quarter_p,target.quarter_pass)]:
        calc,_,success = trial(s,0)
        assert np.isclose(calc,prob,atol=1.e-11,equal_nan=True) and ok==success,(source,prob,calc)
    fake = [trial(i/256,.1) for i in range(256)]
    assert sum(x[1] for x in fake)==target.sampled and sum(x[2] for x in fake)==target.recovered
print('Target selection, Palomar ranks, quarter-cycle controls and all synthetic placements verified.')

previous = pd.read_csv(ROOT/'dr3.csv').set_index('source_id')
match = p[(p.training_label=='J') & p.pred & p.north.eq(0)]
assert set(match.source_id)==set(previous.index)
for sid,rec in previous.iterrows():
    now = g.loc[sid]
    assert np.hypot(now.ra-rec.ra,now.dec-rec.dec)*3600<1.
print('Prior Gaia source IDs and positions verified.')
