"""Fits and calibrated control injections for direct W2 aperture sums."""
from retrieve import ROOT,PRIOR,FRAMES,pd
import numpy as np

PEAK={"four":.933676,"three":.959413}
TAU=2*np.pi
RADS=[3.5,2.,5.]


def save(table,name):
    pd.DataFrame(table).to_csv(ROOT/name,index=False,float_format="%.10g")


def calibrate(d):
    # A separate stellar intercept per calibrator absorbs its unknown flux.
    keep=d.role.eq("cal") & (d.groupby("designation").designation.transform("size")>=4)
    if keep.sum()<15:
        return None
    ids=np.unique(d[keep].designation.to_numpy())
    a=(d.loc[keep,"designation"].to_numpy()[:,None]==ids).astype(float)
    frames=d["index"].unique()
    if set(frames)!=set(d.loc[keep,"index"]):
        return None
    frame=(d["index"].to_numpy()[:,None]==frames[1:]).astype(float)
    x,y=d.x.to_numpy(),d.y.to_numpy()
    u,v=x/512-1,y/512-1
    detector=np.c_[u,v,u*u,v*v,u*v,np.sin(TAU*x),np.cos(TAU*x),np.sin(TAU*y),np.cos(TAU*y)]
    dy=np.log(d.loc[keep,"raw"].to_numpy())
    ans=d.copy()
    for name,p in [("frame",frame),("surface",np.c_[frame,detector])]:
        z=np.c_[a,p[keep]]
        if len(dy)<=z.shape[1]:
            return None
        # Regularize only near-degenerate position terms. Equivalent to one
        # 0.1-valued pseudo-observation per weakly constrained surface term.
        reg=np.zeros(z.shape[1])
        if name=="surface":
            reg[-detector.shape[1]:]=.01
        w=np.ones(len(dy))
        for _ in range(12):
            zt=z.T*w
            b=np.linalg.solve(zt@z+np.diag(reg),zt@dy)
            r=dy-z@b
            scale=max(1e-8,1.4826*np.median(abs(r-np.median(r))))
            w=np.minimum(1,1.345*scale/np.maximum(abs(r),1e-12))
        g=np.exp(p@b[len(ids):])
        ans[name]=ans.raw/g
        ans[name+"_gain"]=g
    ans["ncal"]=keep.sum()
    return ans


def design(d,run):
    # Collapse duplicate exposures, with averaged harmonic predictors.
    _,j=np.unique(d.scan_id,return_inverse=True)
    n=len(np.unique(j))
    if n<8:
        return None
    avg=(np.arange(n)[:,None]==j)/np.bincount(j)[:,None]
    u=TAU*(d.phase.to_numpy()-PEAK[run])
    x=avg@np.c_[np.ones(len(u)),np.cos(u),np.sin(u)]
    fits=[]
    for omit in range(-1,n):
        use=np.arange(n)!=omit
        if np.linalg.matrix_rank(x[use])<3:
            return None
        fits.append(np.linalg.pinv(x[use])@avg[use])
    return np.stack(fits),u


def stats(matrix,flux,angles):
    # extra dimension evaluates all injected phases together
    b=matrix@flux
    c=(b[:,1,:]*np.cos(angles)+b[:,2,:]*np.sin(angles))/b[:,0,:]
    error=c[1:].std(axis=0)*np.sqrt(len(c)-2)
    smallest=c[1:].min(axis=0)
    passed=(c[0]>.03)&(c[0]>3*error)&(smallest>0)
    return c[0],error,smallest,passed


def measure(d,run,info,fits,inj):
    for star,h in d[d.role!="cal"].groupby("designation"):
        design_pair=design(h,run)
        if design_pair is None:
            continue
        matrix,u=design_pair
        meta=dict(**info,designation=star,role=h.role.iloc[0],mag=h.w2mpro.iloc[0],
                  matched=abs(h.w2mpro.iloc[0]-7.777)<=.5,n=h.scan_id.nunique())
        for method in ["raw","frame","surface","surface_gain"]:
            y=h[method].to_numpy()
            c,err,low,ok=stats(matrix,y[:,None],np.array([0]))
            b=matrix[0]@y
            fits.append(dict(**meta,method=method,cosine=c[0],sine=b[2]/b[0],
                             error=err[0],minimum=low[0],passed=ok[0]))
        if meta["role"]!="test" or info["radius"]!=3.5:
            continue
        # Aperture sums are linear on the fixed mask. The unit contribution
        # below was integrated on actual native pixels in the extraction.
        y=h.surface.to_numpy()
        angles=np.arange(32)*TAU/32
        z=h["unit"].to_numpy()[:,None]*np.median(y)*np.cos(u[:,None]-angles)
        for amp in [0,.056,-.056]:
            trial=y[:,None]+amp*z
            assert np.min(trial)>0
            c,err,low,ok=stats(matrix,trial,angles)
            inj.append(dict(**meta,signal=amp,count=len(angles),passed=ok.sum(),
                            median=np.median(c),at_peak=c[0],peak_pass=ok[0]))
