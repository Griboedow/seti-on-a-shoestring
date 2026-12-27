"""Independent checks on image midpoints, overlap and local contrasts."""
from coverage import ROOT,W,np,pd
from astropy.time import Time

z=pd.read_csv(ROOT/"images.csv",dtype={"scan":str})
assert len(z)==1040 and z.filefracday.is_unique
# File names can precede actual shutter openings. Check the coarse counts independently.
s=z.filefracday.astype(str)
mid = Time(pd.to_datetime(s.str[:8],format="%Y%m%d")).mjd+s.str[8:].astype(int)*1e-6+z.exptime/172800
assert abs((mid-z.mjd)*86400).max()<60
phot = pd.read_csv(ROOT/"measurements.csv")
joint = phot.merge(z,on="filefracday")
assert abs((joint.mjd_y-joint.mjd_x)*86400-joint.exptime*.5).max()<.01
sep=abs(mid.to_numpy()[:,None]-W.mjd.to_numpy())*1440
assert np.min(sep-z.exptime.to_numpy()[:,None]/120)>5
assert [(sep.min(axis=0)<=limit).sum() for limit in [15,60,1440]]==[2,7,117]
m=pd.read_csv(ROOT/"masks.csv")
assert len(m)==8 and m.saturated.sum()==0 and (m.peak<m.saturation_dn).all()
d=pd.read_csv(ROOT/"sample.csv")
r=pd.read_csv(ROOT/"recovery.csv")
for row in r.itertuples():
    a=d[(d.event==row.event)&(d.flags_value==0)&(d.chi<=4)&
        (d.sigmag>0)&(d.sigmag<.1)&(d.sep<=1.5)]
    # Work in magnitudes, recomputing each reference median directly.
    med=a[a.filefracday!=row.event].groupby("star").mag.agg(["count","median"])
    eligible=med.index[(med.index>0)&(med["count"]>=15)]
    assert len(eligible)==row.stars
    shifts={}
    for frame,g in a.groupby("filefracday"):
        mag=g.set_index("star").mag
        refs=mag.index.intersection(eligible)
        if 0 in mag and len(refs)>=5:
            shifts[frame]=mag[0]-np.median(mag.loc[refs]-med.loc[refs,"median"])
    observed=shifts.pop(row.event)
    assert len(shifts)==row.base
    contrast=np.log(10)*.4*(np.median(list(shifts.values()))-observed)
    assert abs(contrast-row.log_shift)<1e-7
print("Independent exposure timing, mask counts and field contrasts passed.")
