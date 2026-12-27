"""Reproduce the two contrasts from archived nearby PSF measurements."""
from sample import valid
from match import match,ROOT,W,pd,np,K


def mad(x):
    return 1.4826*np.median(np.abs(x-np.median(x)))


def contrast(event,q,images):
    target = q[(q.star==0)&(q.filefracday==event)].iloc[0]
    assert valid(pd.DataFrame([target])).all()
    z = q[valid(q)].pivot(index="filefracday",columns="star",values="mag")
    baseline = z.drop(index=event)
    usable = (baseline.count()>=15)&(z.columns>0)
    # Center every star on its own off-event median, then adjust all exposures.
    shift = -K*(z-baseline.median())
    local = shift.loc[:,usable]
    calibration = local.median(axis=1).where(local.count(axis=1)>=5)
    adjusted = (shift[0]-calibration).dropna()
    base = adjusted.drop(index=event)
    n = len(base)
    assert n>=15
    signal = adjusted[event]-base.median()
    scatter = mad(base)
    scale = max(scatter,target.sigmag*K)
    image = images[images.filefracday==event].iloc[0]
    scan = W[W.scan_id==image.scan].iloc[0]
    visit = W[W.visit==scan.visit]
    result = dict(event=event,scan=scan.scan_id,minutes=image.minutes,
        W2_relative=scan.y/visit.y.median()-1,W2_mad=mad(visit.y)/visit.y.median(),
        W2_count=len(visit),band=image.filtercode,mag=target.mag,
        err=target.sigmag,chi=target.chi,sep=target.sep,
        stars=usable.sum(),base=n,raw=shift.loc[event,0],
        field=calibration[event],log_shift=signal,mad=scatter,scale=scale,
        fixed_n=baseline[-1].count(),fixed_eligible=bool(np.isfinite(shift.loc[event,-1])))
    return result


if __name__=="__main__":
    images=pd.read_csv(ROOT/"images.csv",dtype={"scan":str})
    d=pd.read_csv(ROOT/"sample.csv")
    fits = pd.DataFrame([contrast(e,q,images) for e,q in d.groupby("event")])
    print(fits.T)
    print("0.6% two-point ideal S/N",np.linalg.norm(.006/fits.scale))
    fits.to_csv(ROOT/"recovery.csv",index=False,float_format="%.8f")
    for star,label in [(0,"target"),(-1,"control")]:
        pairs=match(label,images).query("clean").merge(d[valid(d)&(d.star==star)],on="filefracday")
        delta = pairs.mag_y-pairs.mag_x
        print(label,len(pairs),"median, spread of catalog minus light curve mag",delta.median(),mad(delta))
        print("largest centroid disagreement",
              np.max(np.hypot(pairs.ra_y-pairs.measured_ra,pairs.dec_y-pairs.measured_dec))*3600)
