"""Build paired local visit fluxes and field corrections with a fixed early baseline."""
from stars import *
from datetime import datetime,timezone

COLS=("ra,dec,mjd,scan_id,frame_num,cc_flags,qual_frame,moon_masked,sso_flg,"
      "w1mpro,w1sigmpro,w1snr,w1rchi2,w1sat,w2mpro,w2sigmpro,w2snr,w2rchi2,w2sat")
ZERO={1:309540.,2:171787.}

def robust(a):
    s=np.asarray(a)
    return 1.4826*np.median(np.abs(s-np.median(s)))

def fields():
    g=pd.read_csv(ROOT/"fields.csv",dtype={"cc_flags":str,"name":str})
    a=pd.read_csv(ROOT/"cohort.csv",dtype={"name":str}).set_index("field")
    g["allowed"]=(g.w1mpro>=8.15)&(g.w2mpro>=7.10)
    g["epoch"]=2010.5
    g["pmra"]=0.
    g["pmdec"]=0.
    use=g.slot.eq(0)&g["sample"].eq("candidate")
    for col in ("ra","dec","pmra","pmdec","epoch"):
        g.loc[use,col]=a.loc[g.loc[use,"field"],col].to_numpy()
    return g

def scans(positions,split):
    cond="AND mjd<58474" if split=="early" else "AND mjd>=58494"
    data=query(positions,"neowiser_p1bs_psd",COLS,6./3600.,cond,split)
    assert (data.mjd<58474).all() if split=="early" else (data.mjd>=58494).all()
    coords=positions.iloc[data.idx_in.to_numpy()-1].reset_index(drop=True)
    data["field"]=coords.field
    data["slot"]=coords.slot
    dt=(data.mjd-57388.5)/365.25+2016.-coords.epoch
    data["x"]=(data.ra-coords.ra)*3600.*np.cos(np.deg2rad(coords.dec))-coords.pmra*dt/1000.
    data["y"]=(data.dec-coords.dec)*3600.-coords.pmdec*dt/1000.
    radius=np.hypot(data.x,data.y)
    good=(coords.allowed&(radius<=2.)&(data.qual_frame>=5)&(data.sso_flg==0)&
          data.cc_flags.str[:2].eq("00")&data.moon_masked.str[:2].eq("00"))
    for j in (1,2):
        s=f"w{j}"
        good&=(data[s+"sigmpro"]>0)&(data[s+"snr"]>=(7 if j==1 else 5))&(data[s+"sat"]==0)&(data[s+"rchi2"]<3.)
        data[f"f{j}"]=ZERO[j]*10.**(-.4*data[s+"mpro"])
        data[f"e{j}"]=data[f"f{j}"]*.4*np.log(10.)*data[s+"sigmpro"]
    data["good"]=good
    result=data.sort_values(["field","slot","mjd","scan_id","frame_num","ra","dec"]).reset_index(drop=True)
    raw=result.to_csv(index=False,float_format="%.13g",lineterminator="\n").encode()
    log=dict(half=split,first=positions.field.iloc[0],last=positions.field.iloc[-1],
             sources=len(positions),rows=len(result),kept=int(good.sum()),sha256=hashlib.sha256(raw).hexdigest())
    print(log["first"],log["last"],len(result),int(good.sum()),flush=True)
    return result,log

def summarize(block):
    rows=[]
    for field,t in block[block.good].groupby("field"):
        t=t.sort_values("mjd").copy()
        t["visit"]=(t.mjd.diff()>30).cumsum()
        for (num,slot),v in t.groupby(["visit","slot"]):
            if len(v)<5:continue
            row=dict(field=field,visit=num,slot=slot,n=len(v),mjd=v.mjd.median(),span=v.mjd.max()-v.mjd.min(),
                     x=v.x.median(),y=v.y.median())
            for j in (1,2):
                f=v[f"f{j}"]
                row[f"f{j}"]=f.median()
                row[f"e{j}"]=1.253314*max(robust(f)/np.sqrt(len(v)),
                                    np.linalg.norm(v[f"e{j}"])/len(v))
            rows.append(row)
    return rows

def calibrate(v,base):
    refs=base[base.slot>0].groupby(["field","slot"])[["f1","f2"]].agg(["median","size"])
    refs=refs[refs[("f1","size")]>=5]
    rows=[]
    for (field,visit),t in v.groupby(["field","visit"]):
        if field not in refs.index.get_level_values(0):continue
        ref=refs.loc[field]
        controls=t[t.slot.isin(ref.index)].copy()
        for j in (1,2):
            col=f"f{j}"
            controls[f"r{j}"]=controls[col].to_numpy()/ref.loc[controls.slot,(col,"median")].to_numpy()
        for h in t.itertuples():
            u=controls.loc[controls.slot!=h.slot]
            if len(u)<5:continue
            out=dict(field=field,visit=visit,slot=h.slot,mjd=h.mjd,n=h.n,span=h.span,
                     x=h.x,y=h.y,comparisons=len(u))
            for j in (1,2):
                r=u[f"r{j}"]
                corr=r.median()
                f=getattr(h,f"f{j}")/corr
                rel=1.253314*robust(r)/np.sqrt(len(r))/corr
                out[f"correction{j}"]=corr
                out[f"field_error{j}"]=rel
                out[f"f{j}"]=f
                out[f"e{j}"]=np.hypot(getattr(h,f"e{j}")/corr,f*np.hypot(rel,.01))
            rows.append(out)
    return pd.DataFrame(rows)

def run(split):
    if split=="late":
        assert (ROOT/"prediction.json").is_file()
    g=fields()
    groups=g.field.unique()
    all_visits=[];manifest=[]
    for i in range(0,len(groups),4):
        t=g[g.field.isin(groups[i:i+4])].reset_index(drop=True)
        a,b=scans(t,split)
        all_visits.extend(summarize(a))
        manifest.append(b)
        if "--one" in sys.argv:
            print(a[["w1sat","w2sat","cc_flags","moon_masked","qual_frame"]].head())
            print("Visits",len(all_visits))
            return
    v=pd.DataFrame(all_visits)
    d=calibrate(v,v if split=="early" else pd.read_csv(ROOT/"early_raw.csv"))
    for name,r in [("raw",v),("manifest",pd.DataFrame(manifest)),("visits",d)]:
        r.to_csv(ROOT/f"{split}_{name}.csv",index=False,float_format="%.13g",lineterminator="\n")
    print(split,"quality visits",len(v),"calibrated",len(d),"targets",(d.slot==0).sum(),flush=True)

if __name__=="__main__":run("late" if "--late" in sys.argv else "early")
