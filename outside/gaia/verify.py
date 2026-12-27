"""Independent coefficient, held-out error, injection and WISE timing checks."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT=Path(__file__).resolve().parent
PROJECT=ROOT.parents[1]
fits=pd.read_csv(ROOT/"results.csv")
epochs=pd.read_csv(ROOT/"epochs.csv")
clock=pd.read_csv(PROJECT/"epoch/fits.csv").query(
    "mode=='joint' and band=='rv' and not elliptic").iloc[0]
scans=pd.read_csv(PROJECT/"floor/target.csv").sort_values("mjd")
# Restore the first scan directly from the known epoch and nearest integer orbit.
tab=(scans.mjd+2400000.5-clock.epoch)/clock.period
t0=clock.epoch+clock.period*(np.floor(tab)+scans.phase)
t0=t0+(scans.mjd+2400000.5-t0).div(clock.period).round()*clock.period
clocks=pd.read_csv(PROJECT/"pair/clock/clocks.csv")
angles=clocks.query("family=='orbit' or (family=='annual' and offset==-2)").peak_rad.to_numpy()
assert np.isclose(clocks.iloc[0].frequency,1/clock.period,atol=1e-10,rtol=0)


def check(name,band):
    d=epochs[epochs.source==name].copy()
    keep=d.group.map(d.group.value_counts()).to_numpy()>1
    d=d[keep]
    t=d["t_"+band].to_numpy()
    y=d[band].to_numpy()
    g,j,n=np.unique(d.group,return_inverse=True,return_counts=True)
    offsets=np.eye(len(g))[j]
    wt=1/np.sqrt(n[j])
    held_ms=[]
    beta=[]
    radial=2*np.pi*(t-clock.epoch)/clock.period
    phase=2*np.pi*(t-t0.iloc[0])/clock.period-angles[0]
    other=phase+angles[0]-angles[1]-4*np.pi*(t-t0.iloc[0])/365.25
    def trig(v):
        return np.c_[np.cos(v),np.sin(v)]
    u=trig(phase)
    a=trig(other)
    twice=trig(2*radial)
    designs=[np.c_[u,a,twice],np.c_[u,twice],np.c_[a,trig(2*other)],u]
    row=fits[(fits.band==band)&(fits.weight=="group")&(fits.source==name)].iloc[0]
    for x in designs:
        err=[]
        b=[]
        for k in range(-1,len(g)):
            hold=j==k
            dummy=offsets[:,np.arange(len(g))!=k]
            full=np.column_stack([x,dummy])
            A=full[~hold]*wt[~hold,None]
            v=np.linalg.lstsq(A,(y*wt)[~hold],rcond=None)[0][:x.shape[1]]
            b.append(v)
            if k>=0:
                resid=y[hold]-x[hold]@v
                err.append(np.var(resid))
        held_ms.append(np.mean(err))
        beta.append(np.array(b))
    compare=np.r_[beta[0][0,[0,2]],beta[1][0,[2,3]],held_ms[1:]]
    np.testing.assert_allclose(compare,[row.orbit,row.seasonal,row.cos2,row.sin2,
                                         row.mse_orbit,row.mse_seasonal,row.mse_first],atol=2e-10)
    delete=pd.read_csv(ROOT/"deletions.csv")
    delete=delete[(delete.source==name)&(delete.band==band)&(delete.weight=="group")]
    np.testing.assert_array_equal(delete.omit,g)
    np.testing.assert_allclose(delete[["orbit","seasonal","cos2"]],
                               np.c_[beta[0][1:,0],beta[0][1:,2],beta[1][1:,2]],atol=2e-10)
    dc=delete.orbit-delete.seasonal
    np.testing.assert_allclose([row.orbit_se,row.difference_se,row.cos2_se],
        [a.std(ddof=0)*np.sqrt(len(g)-1) for a in (delete.orbit,dc,delete.cos2)])
    if name!="photometry" or band!="g":
        return
    injections=pd.read_csv(ROOT/"injections.csv")
    signs=np.random.default_rng(1817).choice([-1,1],(len(g),4096))
    # Solve all artificial signals using group-specific intercepts.
    x=designs[0]
    base=[]
    for k in range(-1,len(g)):
        w=np.where(j==k,0.,wt**2)
        A=np.c_[x,offsets[:,np.arange(len(g))!=k]]
        normal=A.T*w
        base.append(np.linalg.solve(normal@A,normal@(y[:,None]*signs[j]))[[0,2]])
    for r in injections.itertuples():
        b=np.array(base)
        b[:,0]+=r.orbit
        b[:,1]+=r.seasonal
        c=b[:,0]
        delta=c-b[:,1]
        def good(arr):
            se=np.sqrt(((arr[1:]-arr[1:].mean(axis=0))**2).sum(axis=0)*(len(g)-1)/len(g))
            return (arr[0]>2*se)&(arr[1:]>0).all(axis=0)
        assert np.sum(good(c)&good(delta))==r.selected


if __name__=="__main__":
    for name in epochs.source.unique():
        for band in ["g","bp","rp"]:
            check(name,band)
    old=pd.read_csv(PROJECT/"chromosphere/photometry.csv")
    dt=abs(old.bjd_tdb.to_numpy()[:,None]-t0.to_numpy())
    assert len(old)==116 and np.isfinite(dt).all()
    assert np.isclose(dt.min(),2.195967,atol=.000001,rtol=0)
    assert not len(pd.read_csv(ROOT/"within_day.csv"))
    assert set(epochs[epochs.source=="photometry"].transit_id)==set(old[old.eligible].transit_id)
    frame=pd.read_csv(PROJECT/"phase/neowise.csv").query('source=="LHS1817" and band==2')
    assert abs(abs(old.bjd_tdb.to_numpy()[:,None]-frame.bjd.to_numpy()).min()-dt.min()) < 2e-6
    m=pd.read_csv(ROOT/"matched.csv")
    t=epochs.set_index("transit_id")
    separation=(t.loc[m.transit_id,"t_g"].to_numpy()-t.loc[m.neighbor_id,"t_g"].to_numpy())*86400
    np.testing.assert_allclose(separation,m.seconds_after)
    assert len(m)==89 and max(abs(separation))<3
    print("Both stars, three bands, injections, omissions and all 116 G transit times checked.")
