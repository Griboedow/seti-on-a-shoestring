"""Simultaneous changes across detectors, without a fitted orbital template."""
from field import ROOT,TARGET,np,pd
from download import MARCH,FRAMES
from model import calibrate

PRE=ROOT.parent/"detector"


def tables():
    d3=pd.read_csv(ROOT/"apertures.csv.gz")
    d2=pd.read_csv(PRE/"apertures.csv.gz").merge(pd.read_csv(PRE/"filled.csv.gz"),
           on=["designation","index"],validate="one_to_one")
    return d2[d2["index"].isin(FRAMES[FRAMES.run=="four"].index)],d3


def selected(d,r,mode):
    f,u=("sum","gain") if mode=="strict" else ("corrected","unit")
    t=d.assign(raw=d[f"{f}{r}"],unit=d[f"{u}{r}"]).dropna(subset="raw")
    z=calibrate(t)
    assert z is not None
    return z[z.role!="cal"]


def score(a,b):
    # Recompute both means from scratch on each deletion.
    x=a/a.mean()-1
    y=b/b.mean()-1
    s0=y@y
    s1=(y-x)@(y-x)
    s2=(y-2*x)@(y-2*x)
    return 1-s2/s0,1-s1/s0,np.corrcoef(x,y)[0,1]


def prediction(pair,injected):
    q=pair[["scan_id","surface2","surface3","phase"]].copy()
    if injected:
        # All rows for this W3 star determine its original median amplitude.
        scans=q.groupby("scan_id").surface2.mean()
        amplitude=2*(q.scan_id.map(scans)/scans.mean()-1)
        q["surface3"]+=pair.unit*pair.level*amplitude
    s=q.groupby("scan_id").mean()
    assert len(s)>=7
    a,b=s.surface2.to_numpy(),s.surface3.to_numpy()
    full=score(a,b)
    loo=np.stack([score(np.delete(a,i),np.delete(b,i)) for i in range(len(s))])
    common=full[2]>0 and full[0]>0 and loo[:,0].min()>0
    red=common and full[0]>full[1] and np.all(loo[:,0]>loo[:,1])
    phase=2*np.pi*s.phase.to_numpy()
    z=np.c_[np.ones(len(s)),np.cos(phase),np.sin(phase)]
    residual=np.c_[a,b]-z@np.linalg.lstsq(z,np.c_[a,b],rcond=None)[0]
    return dict(n=len(s),correlation=full[2],improve2=full[0],improve1=full[1],
        min2=loo[:,0].min(),min_vs_one=(loo[:,0]-loo[:,1]).min(),
        residual=np.corrcoef(residual.T)[0,1],common=common,red=red)


def run():
    d2,d3=tables()
    points,tests,coverage=[],[],[]
    for radius in [3.5,2.,5.]:
        w=selected(d2,radius,"filled")
        for mode in ["filled","strict"]:
            z=selected(d3,radius,mode)
            for name,g in z.groupby("designation"):
                target=name==TARGET
                for comparator in [TARGET]+([name] if not target and mode=="filled" else []):
                    h=w[w.designation==comparator][["index","surface"]]
                    pair=g[["index","surface","unit","surface_gain"]].merge(
                        h,on="index",suffixes=("3","2"),validate="one_to_one")
                    pair=pair.merge(MARCH[["scan_id","frame_num","phase"]],left_on="index",right_index=True)
                    pair["level"]=g.surface.median()
                    kind="target" if target else ("field3" if comparator==TARGET else "field23")
                    info=dict(radius=radius,mode=mode,kind=kind,star=name)
                    coverage.append(dict(**info,frames=len(pair),scans=pair.scan_id.nunique()))
                    if target or (radius==3.5 and mode=="filled" and pair.scan_id.nunique()>=7):
                        points.append(pair.assign(**info))
                    if pair.scan_id.nunique()<7:continue
                    for injected in ([False,True] if kind=="field3" else [False]):
                        tests.append(dict(**info,injected=injected,**prediction(pair,injected)))
    pd.concat(points).to_csv(ROOT/"pairs.csv",index=False,float_format="%.12g")
    fits=pd.DataFrame(tests)
    fits.to_csv(ROOT/"fits.csv",index=False,float_format="%.10g")
    pd.DataFrame(coverage).to_csv(ROOT/"coverage.csv",index=False)
    print(fits.query("kind=='target' or (mode=='filled' and radius==3.5)").round(4).to_string(index=False))
    h=pd.read_csv(ROOT/"defects.csv.gz")
    print(h.groupby("radius").error.agg(["size",lambda e:abs(e).quantile(.9)]))


if __name__=="__main__":
    run()
