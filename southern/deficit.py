"""The prespecified last-integration contrast and diagnostics at the exact doubled frequencies."""
from search import *
from last_row import EXTRA
from stack import line
FR=FRAMES+["fixed_receiver"]
MID=len(OFFSETS)//2

def forecast16(q):
    t=q.tstart.to_numpy()[:,None,None]+q.tsamp.to_numpy()[:,None,None]*(15.+np.array([0.,.5,1.])[None,None,:])/86400
    receiver=directions(t,PARKES)
    anchor=directions(anchors().mjd.to_numpy(),GBT)
    return receiver[:,None,:,:,:]/anchor[:,:,None,None,None]

def record(g,split,out,dates,values,visits):
    for k,frame in enumerate(FR):
        for j,name in enumerate(("target","reference","contrast")):
            s=values[j,k].astype(float)
            out.append(dict(sample=split,band=g.band.iloc[0],frame=frame,series=name,at_zero=s[MID],
                        lower=int((s<=s[MID]).sum()),n=len(s)))
            for d,day in enumerate(sorted(g.day.unique())):
                dates.append(dict(sample=split,band=g.band.iloc[0],frame=frame,series=name,day=day,
                                 at_zero=visits[d,j,k,MID]))

def summary(arr,part):
    stats=[]
    for name,ids in [("inertial",[0]),("compensated",[1]),("joint",[0,1]),("fixed_receiver",[2])]:
        v=arr[:,:,ids].mean(axis=(0,2),dtype=np.float64)
        for k,series in enumerate(("target","reference","contrast")):
            a=v[k]
            ix=int((a<=a[MID]).sum())
            stats.append(dict(sample=part,frame=name,series=series,value=a[MID],lower_rank=ix,
                 positions=len(a),lower_fraction=ix/len(a),grid_sd=a.std(),minimum_offset=OFFSETS[a.argmin()]))
    return pd.DataFrame(stats)

def last_values(q,g,tracks):
    x=[]
    for i,r in enumerate(g.itertuples()):
        h=q.iloc[i]
        assert h.key==r.key
        y=np.load(EXTRA/f"{r.key}_{r.band}.npy")
        x.append(score_scan(r,h,tracks[:,i],power=y[None,:]))
    return combine(g,np.stack(x))

def main():
    q=pairs()
    masks=pd.read_csv(ROOT/"forecast.csv")
    tracks=forecast16(q)
    records=[];dates=[];old=[];new=[]
    while not (ROOT/"manifest_last.csv").exists():
        if "--watch" not in sys.argv or datetime.now(timezone.utc)>=datetime(2026,12,16,0,10,tzinfo=timezone.utc):
            raise SystemExit("Waiting for last integrations")
        time.sleep(45)
    for band in [0,1]:
        g=masks[masks.band==band].reset_index(drop=True)
        for split in ["early","late"]:
            with np.load(SCR/f"{split}_b{band}.npz") as f:
                record(g[g.split==split],split,records,dates,f["total"],f["visits"])
                old.append(f["total"])
        v,w=last_values(q,g,tracks[:,band])
        record(g,"last",records,dates,v,w)
        new.append(v)
        np.savez_compressed(EXTRA/f"total_{band}.npz",total=v,visits=w)
    y=pd.concat([summary(np.stack(old),"original"),summary(np.stack(new),"last")],ignore_index=True)
    for name,d in [("deficit",y),("deficit_dates",pd.DataFrame(dates)),("deficit_scores",pd.DataFrame(records))]:
        d.to_csv(ROOT/f"{name}.csv",index=False,lineterminator="\n")
    print(y[y.frame=="joint"].round(6).to_string(index=False),flush=True)

if __name__=="__main__":main()
