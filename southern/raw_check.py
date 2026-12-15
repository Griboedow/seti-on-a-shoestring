"""Independent check in native channels, without the 512-bin calibration or matched filter."""
from deficit import *

def inspect(r,h,y,models,row0):
    first=(h.fch1+h.foff*r.first)*1e6
    step=h.foff*1.e6
    centre=2*r.anchor_hz
    around=np.arange(-80,81)
    rows=[];profiles=[]
    for i,spec in enumerate(y):
        for k,motion in enumerate(FRAMES):
            start=getattr(r,"start_"+motion)
            end=getattr(r,"stop_"+motion)
            # Separately compute a straight chord from the previously published endpoints.
            expected=start+(end-start)*(i+row0+.5)/15.
            exact=centre*models[k,i,1]
            channel=int(np.rint((expected-first)/step))
            assert abs(expected-exact)<step
            x=spec[channel-512:channel+513].astype(float)
            assert len(x)==1025
            sides=np.r_[x[:384],x[-384:]]
            continuum=np.mean(sides)
            scatter=np.std(sides)
            core=np.mean(x[511:514])
            val=np.sqrt(3.)*(core-continuum)/scatter
            rows.append(dict(key=r.key,day=r.day,source=r.source,band=r.band,frame=motion,
                row=i+row0,channel=r.first+channel,chord_hz=expected,curvature_hz=exact-expected,
                core=core,continuum=continuum,scatter=scatter,
                fractional=core/continuum-1.,score=val))
            profiles.append((x[around+512]-continuum)/scatter)
    return rows,profiles

def main():
    q=pairs()
    masks=pd.read_csv(ROOT/"forecast.csv")
    with np.load(SCR/"paths.npz") as f:early=f["ratio"]
    last=forecast16(q)
    records=[];spectra=[]
    for mode in ["main","last"]:
        if mode=="last" and "--main" in sys.argv:break
        for r in masks.itertuples():
            j=int(q.index[q.key==r.key][0])
            h=q.loc[j]
            if mode=="main":
                a,b=inspect(r,h,read(r),early[:,r.band,j],0)
            else:
                y=np.load(EXTRA/f"{r.key}_{r.band}.npy")
                a,b=inspect(r,h,y[None,:],last[:,r.band,j],15)
            records.extend(a);spectra.extend(b)
    v=pd.DataFrame(records)
    v["sample"]=np.where(v.row==15,"last","original")
    out=v.groupby(["sample","source","frame"],as_index=False).agg(
        n=("score","size"),response=("score","mean"),median=("score","median"),
        fractional=("fractional","mean"),negative=("score",lambda a:int((a<0).sum())),
        scatter=("score","std"),chord_error=("curvature_hz",lambda a:np.max(abs(a))))
    print(out.round(5).to_string(index=False),flush=True)
    if "--main" in sys.argv:return
    spectra=np.stack(spectra)
    curves=[]
    for (sample,source,frame),g in v.groupby(["sample","source","frame"]):
        y=spectra[g.index].mean(axis=0)
        curves.extend(dict(sample=sample,source=source,frame=frame,offset=k-80,mean=a) for k,a in enumerate(y))
    for name,t in [("raw_measurements",v),("raw_summary",out),("raw_profiles",pd.DataFrame(curves))]:
        t.to_csv(ROOT/(name+".csv"),index=False,float_format="%.13g",lineterminator="\n")
if __name__=="__main__":main()
