"""Cross-check estimates by dot products and compare to published catalog fits."""
from field import ROOT,TARGET,np,pd

p=pd.read_csv(ROOT/"pairs.csv")
fits=pd.read_csv(ROOT/"fits.csv")
for row in fits.itertuples():
    if row.kind!="target" and (row.radius!=3.5 or row.mode!="filled"):
        continue
    g=p[(p.radius==row.radius)&(p["mode"]==row.mode)&(p.star==row.star)&(p.kind==row.kind)]
    z=g.groupby("scan_id")[["surface2","surface3","unit","level"]].mean()
    assert len(z)==row.n
    a=z.surface2.to_numpy()
    b=z.surface3.to_numpy()
    if row.injected:
        b=b+2*(a/a.mean()-1)*z.unit.to_numpy()*z.level.to_numpy()
    scores=[]
    for i in range(-1,len(z)):
        keep=np.arange(len(z))!=i
        x,y=a[keep],b[keep]
        x=(x-x.mean())/x.mean()
        y=(y-y.mean())/y.mean()
        scores.append([(2*k*(x@y)-k*k*(x@x))/(y@y) for k in [1,2]])
    one,two=np.array(scores).T
    np.testing.assert_allclose([one[0],two[0],two[1:].min(),(two-one)[1:].min()],
        [row.improve1,row.improve2,row.min2,row.min_vs_one],atol=2e-7)
    assert row.common==bool(min(two)>0)
    assert row.red==bool(min(two)>0 and min(two-one)>0)
h=pd.read_csv(ROOT/"single_band.csv")
archive=pd.read_csv(ROOT.parents[1]/"phase/harmonics.csv")
for r in h.query("source=='catalog' and sample=='full' and omit=='none'").itertuples():
    f=archive.query("source=='LHS1817' and run==@r.run and band==@r.band")
    assert len(f)==1 and abs(r.free-f.frac.iloc[0])<1e-6
flags=pd.read_csv(ROOT/"flags.csv")
assert not flags.bit27.any()
target=flags[flags.role=="target"]
assert len(target)==2 and (target.spike_already_bad==target.bit28).all()
assert set(target["index"])=={2,12}
t=pd.read_csv(ROOT/"joint_veto.csv")
assert not t[t.star==TARGET].common.any()
print("Prediction, control injection, omission, catalog amplitude and mask checks passed.")
