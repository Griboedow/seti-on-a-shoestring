"""Independent least-squares calculations and optional direct pixel injection."""
import sys
from model import ROOT,PRIOR,FRAMES,PEAK,np,pd


def fit(g,flux,peak):
    t=g.assign(signal=flux).groupby("scan_id")[["phase","signal"]].mean()
    u=2*np.pi*(t.phase-peak)
    x=np.c_[np.ones(len(t)),np.cos(u),np.sin(u)]
    estimates=[]
    for i in range(-1,len(t)):
        keep=np.arange(len(t))!=i
        b=np.linalg.lstsq(x[keep],t.signal[keep],rcond=None)[0]
        estimates.append(b[1]/b[0])
    c=np.array(estimates)
    se=np.sqrt((len(t)-1)*np.mean((c[1:]-c[1:].mean())**2))
    return c[0],se,c[1:].min()


def offline():
    p=pd.read_csv(ROOT/"points.csv").merge(FRAMES[["scan_id","phase"]],left_on="index",right_index=True)
    b=pd.read_csv(ROOT/"fits.csv")
    tests=pd.read_csv(ROOT/"injections.csv")
    report=pd.read_csv(ROOT/"summary.csv")
    for row in report.itertuples():
        scans=p[(p.run==row.run)&(p.radius==3.5)&(p["mode"]=="filled")]
        c=fit(scans,scans.surface,PEAK[row.run])
        # Average phase instead of averaging two nearly identical sinusoids.
        np.testing.assert_allclose(c,[row.coefficient,row.error,row.delete_minimum],atol=2e-7)
        controls=b[(b.role=="test")&(b.run==row.run)&(b.radius==3.5)&(b["mode"]=="filled")]
        if row.stars=="matched":
            controls=controls[controls.matched]
        assert len(controls)==row.nstars and controls.cosine.max()<c[0]
        checks=tests[(tests.run==row.run)&(tests["mode"]=="filled")&
                     tests.designation.isin(controls.designation)]
        assert tuple(checks.groupby("signal").passed.sum())==(row.negative,row.null,row.positive)
        assert row.passed and c[0]>max(.03,3*c[1]) and c[2]>0
    print("Both seasons, sample sizes, deletion errors and control counts verified.")


def pixel_check():
    from extract import load,normal,weight,TARGET
    data=pd.read_csv(ROOT/"apertures.csv.gz").merge(
        pd.read_csv(ROOT/"filled.csv.gz"),on=["designation","index"],validate="one_to_one")
    a=data.query("role=='test'").dropna(subset=["corrected3.5"])
    for f in FRAMES.itertuples():
        im,mask,_=load(f)
        row=a[a["index"]==f.Index].iloc[0]
        cx,cy=int(round(row.x)),int(round(row.y))
        v,u=np.mgrid[cy-12:cy+13,cx-12:cx+13]
        block=im[v,u].astype(float)
        good=(mask[v,u]%(2**19)==0)&np.isfinite(block)
        dx,dy=u-row.x,v-row.y
        r=np.hypot(dx,dy)
        w=weight(dx,dy,3.5)
        template=normal(dx)*normal(dy)*(r<=7.5)
        template/=template.sum()
        def aperture(value):
            injected=block+value*template
            sky=np.median(injected[good&(r>=8)&(r<=12)])
            return np.sum(w[good]*(injected[good]-sky))/(1-row["loss3.5"])
        np.testing.assert_allclose(aperture(0),row["corrected3.5"],rtol=1.e-6)
        np.testing.assert_allclose((aperture(500)-aperture(0))/500,row["unit3.5"],atol=1e-8)
    print("Direct remeasurement after pixel injection passed in every exposure.")


if __name__=="__main__":
    offline()
    if "--pixels" in sys.argv:
        pixel_check()
