"""Measure raw signals on the exact exposure grid of EPIC 249706694."""
import os
for name in ["OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"]:
    os.environ[name]="1"
from scipy.interpolate import BSpline
from scipy.linalg import qr
from scipy.ndimage import maximum_filter1d
from fetch import HERE, SCR, TARGET, np, pd, fits, chosen, filename, hashlib

SHIFTS=512


def load(epic):
    fn=SCR/filename(epic)
    expected=pd.read_csv(HERE/"files.csv").set_index("epic").loc[epic]
    assert hashlib.sha256(fn.read_bytes()).hexdigest()==expected.sha256
    with fits.open(fn) as h:
        f,k=h[1].data,h[1].header
        assert h[0].header["CHANNEL"]==42 and h[0].header["CAMPAIGN"]==15
        assert h[0].header["KEPLERID"]==epic
        mask=(h[2].data&1)>0
        raw=f["RAW_CNTS"].astype(float)
        calibrated=f["FLUX"].astype(float)
        t,x,y=[f[key].astype(float) for key in ["TIME","POS_CORR1","POS_CORR2"]]
        col=k["1CRV4P"]+np.arange(raw.shape[2])
        row=k["2CRV4P"]+np.arange(raw.shape[1])
        factor=k["INT_TIME"]*k["NUM_FRM"]/k["GAIN"]
        assert k["1CRV4P"]==k["1CRV5P"] and k["2CRV4P"]==k["2CRV5P"]
        good=(f["QUALITY"]==0)&np.isfinite(t+x+y)
        good&=((raw>=0)==mask).all(axis=(1,2))
        good&=(np.isfinite(calibrated)==mask).all(axis=(1,2))
        raw[:,~mask]=0
        calibrated[:,~mask]=0
        total=calibrated.sum(axis=(1,2))
        good&=total>0
        return dict(epic=epic,t=t,x=x,y=y,col=col,row=row,mask=mask,raw=raw,cal=calibrated,
                    factor=factor,dt=k["TIMEDEL"],cad=f["CADENCENO"].astype(int),good=good)


def schedule(d):
    assert (np.diff(d["cad"])==1).all()
    dt=d["dt"]
    j=np.arange(len(d["cad"]))
    keep=np.isfinite(d["t"])
    t=np.interp(j,j[keep],d["t"][keep]-dt*j[keep])+dt*j
    z=np.zeros_like(t)
    for r in pd.read_csv(HERE.parents[1]/"smear/events.csv").itertuples():
        a=r.bkjd-r.duration_hours/48
        b=r.bkjd+r.duration_hours/48
        z+=1.e-6*r.depth_ppm*np.maximum(0,np.minimum(b,t+dt/2)-np.maximum(a,t-dt/2))/dt
    shifts=np.r_[0,np.rint(np.linspace(1,len(z)-1,SHIFTS)).astype(int)]
    assert len(set(shifts))==SHIFTS+1
    return t,shifts,np.column_stack([np.roll(z,s) for s in shifts])


def trends(t,x,y):
    # Identical daily knot spacing and cubic pointing terms to five/irregular.
    knots=np.r_[np.repeat(t.min(),4),np.arange(t.min()+1,t.max(),1),np.repeat(t.max(),4)]
    q=BSpline.design_matrix(t,knots,3).toarray()
    a,b=x/.1,y/.1
    return np.column_stack([q,*[a**k*b**(m-k) for m in [1,2,3] for k in range(m+1)],
                            (t-t.mean())*a,(t-t.mean())*b])


def evaluate(X,y,H):
    """Residualize by QR. Columns of y are loss-positive responses."""
    q,r,_=qr(X,pivoting=True,mode="economic")
    q=q[:,abs(r.diagonal())>abs(r[0,0])*1.e-11]
    norm=(H*H).sum(axis=0)-np.square(q.T@H).sum(axis=0)
    assert np.all(norm>0)
    residual=y-q@(q.T@y)
    return (H.T@residual)/norm[:,None],q.shape[1],norm


def analyze(d,target,t,shifts,H):
    assert np.array_equal(d["cad"],target["cad"])
    good=d["good"]
    reference=good & (maximum_filter1d(H[:,0],size=5,mode="constant")==0)
    assert reference.sum()>1000
    j=int(np.median(d["cal"][reference].sum(axis=1),axis=0).argmax())
    c=d["col"][j]
    column=d["cal"][reference,:,j]
    floor=np.percentile(column,5,axis=0)
    peak=np.median(column,axis=0).max()
    flat=np.lib.stride_tricks.sliding_window_view(floor,3).min(axis=1).max()/peak
    factor=np.median(d["cal"][reference].sum(axis=(1,2)))*d["factor"]
    raw=d["raw"][good]
    unit=-np.column_stack([raw.sum(axis=(1,2)),raw[:,:,j].sum(axis=1)])/factor
    channel=550 in d["col"]
    rows=d["row"][d["mask"][:,j]]
    labels=["all","column"]
    if d["epic"]==TARGET:
        assert c==550
        target["per_pixel"]=factor/len(rows)
    elif channel:
        # Keep the larger of the two identical overlapping sets of column rows.
        jj=int(np.flatnonzero(d["col"]==550).item())
        rows=d["row"][d["mask"][:,jj]]
        if len(rows):
            unit=np.c_[unit,-raw[:,:,jj].sum(axis=1)/(len(rows)*target["per_pixel"])]
            labels.append("physical")
    power=(H[good]**2).sum(axis=0)/np.sum(H[:,0]**2)
    info=dict(epic=d["epic"],n=sum(good),overlap=sum(H[good,0]>0),power=power[0],
              column=c,flat=flat,peak=peak,counts=factor,
              row_column=550 if channel else c,rows=" ".join(map(str,rows)),
              eligible=sum(good)>=3000 and power[0]>=.7)
    if not info["eligible"]:
        return info,None
    X=trends(t,d["x"],d["y"])[good]
    b,rank,norm=evaluate(X,unit,H[good])
    z=pd.DataFrame(b,columns=labels)
    info["rank"]=rank
    z["shift"]=shifts
    z["power"]=power
    z["remaining"]=norm/np.sum(H[:,0]**2)
    z["epic"]=d["epic"]
    if not channel or d["epic"]==TARGET:
        off=d["mask"].copy()
        off[:,j]=False
        rest=raw[:,off]
        # Constant scaling improves conditioning of the fractional pixel basis.
        features=rest/rest.sum(axis=1,keepdims=True)
        features=(features-features.mean(axis=0))*1e5
        alt,rank,_=evaluate(np.c_[X,features],unit[:,1:2],H[good])
        z["shape"]=alt[:,0]
        info["shape_rank"]=rank
    return info,z


def extract():
    target=load(TARGET)
    t,shifts,H=schedule(target)
    rows,results=[],[]
    for epic in chosen():
        d=target if epic==TARGET else load(epic)
        if epic==249673118:
            small=d
        if epic==249673195:
            # The smaller and larger stamps report the same six physical pixels.
            a=small["raw"][:,:,550-small["col"][0]]
            b=d["raw"][:,small["row"]-d["row"][0],550-d["col"][0]]
            both=d["good"]&small["good"]
            np.testing.assert_array_equal(a[both],b[both])
        r,z=analyze(d,target,t,shifts,H)
        print(epic,r["n"],round(r["power"],3),r["eligible"],flush=True)
        rows.append(r)
        if z is not None:
            results.append(z)
    pd.DataFrame(rows).to_csv(HERE/"stars.csv",index=False,float_format="%.11g")
    pd.concat(results).to_csv(HERE/"placements.csv.gz",index=False,float_format="%.11g",
                              compression={"method":"gzip","mtime":0})


if __name__=="__main__":
    extract()
