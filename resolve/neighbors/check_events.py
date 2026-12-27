"""Recompute the reported bounds and check their defining shifts by direct fits."""
from extract import HERE, TARGET, np, pd, load, schedule, trends
import sys

sample=pd.read_csv(HERE/"event_samples.csv.gz",index_col="shift")
events=pd.read_csv(HERE/"events.csv")
omitted=pd.read_csv(HERE/"omissions.csv",dtype={"omit":str})
assert len(sample)==4308 and len(events)==56
extreme={}
for r in events.itertuples():
    a=sample[r.model+str(r.event)].dropna()
    null=a.drop(index=0)
    assert len(null)==r.shifts
    k=int(.05*len(a)/56)
    tail=null.nsmallest(k)
    lower=tail.max()
    extreme[r.model,r.event]=tail.idxmax()
    np.testing.assert_allclose([a[0],lower,a[0]-lower],[r.measured,r.lower_noise,r.upper],atol=2e-7)
    excluded=np.mean(null<1+lower)
    missed=np.mean(null<lower)
    np.testing.assert_allclose([excluded,missed],[r.power,r.unit_miss])
    assert r.below_unit==bool(excluded>=.8 and missed<=.01 and k>=2 and r.upper<1)
print("All 56 event comparisons and empirical tails verified")


def check_raw():
    stars=pd.read_csv(HERE/"stars.csv").set_index("epic")
    g=pd.read_csv(HERE/"geometry.csv").set_index("epic")
    bright=sorted(set(g[g.kp.between(8.5,10.5)&~g.prior].index)-{TARGET})
    target=load(TARGET)
    t,_,P=schedule(target)
    dt=target["dt"]
    h=[]
    for box in pd.read_csv(HERE.parents[1]/"smear/events.csv").itertuples():
        a=np.maximum(t-dt/2,box.bkjd-box.duration_hours/48)
        b=np.minimum(t+dt/2,box.bkjd+box.duration_hours/48)
        h.append(np.maximum(0,b-a)/dt*box.depth_ppm*1.e-6)
    H=np.array(h).T
    np.testing.assert_allclose(H.sum(axis=1),P[:,0],atol=1.e-12)
    for model,ids in [("target",[TARGET]),("bright",bright),("physical",[249645244,249673195])]:
        test="physical" if model=="target" else model
        z=np.column_stack([np.roll(H[:,k],extreme[test,k+1]) for k in range(28)])
        actual,critical,refits=[],[],[]
        for epic in ids:
            d=target if epic==TARGET else load(epic)
            good=d["good"]
            X=trends(t,d["x"],d["y"])[good]
            y=d["raw"][good]
            if model=="target":
                loss=-y.sum(axis=(1,2))/stars.counts[epic]
            elif model=="bright":
                loss=-y[:,:,stars.column[epic]-d["col"][0]].sum(axis=1)/stars.counts[epic]
            else:
                j=550-d["col"][0]
                loss=-y[:,d["mask"][:,j],j].mean(axis=1)*12/stars.counts[TARGET]
            data=np.c_[H[good],z[good],loss]
            res=data-X@np.linalg.lstsq(X,data,rcond=None)[0]
            B,Y=res[:,:28],res[:,-1]
            den=np.square(H).sum(axis=0)
            output=np.empty((2,28))
            for j in range(28):
                other=np.delete(B,j,axis=1)
                pair=res[:,[j,j+28]]
                w=pair-other@np.linalg.solve(other.T@other,other.T@pair)
                norm=(w*w).sum(axis=0)
                usable=(norm>=.3*den[j])&((data[:,[j,j+28]]**2).sum(axis=0)>=.5*den[j])
                output[:,j]=np.where(usable,(w.T@Y)/norm,np.nan)
            actual.append(output[0])
            critical.append(output[1])
            e=[]
            for skip in omitted.omit:
                drop=[] if skip=="none" else [int(i)-1 for i in skip.split(",")]
                e.append(np.linalg.lstsq(np.c_[B.sum(axis=1),B[:,drop]],Y,rcond=None)[0][0])
            refits.append(e)
        answer=events[events.model==test]
        expected=answer.target if model=="target" else answer.measured
        np.testing.assert_allclose(np.nanmedian(actual,axis=0),expected,atol=1.e-7)
        if model!="target":
            np.testing.assert_allclose(np.nanmedian(critical,axis=0),answer.lower_noise,atol=1.e-7)
        np.testing.assert_allclose(np.median(refits,axis=0),omitted[model],atol=1.e-7)
    print("All defining shifts and omission fits checked from raw pixels")


if "--raw" in sys.argv:
    check_raw()
