"""How often would a line-shaped decrement survive the low-power last-row check?"""
from deficit import *

def altered(y,r,h,tracks,frequencies,depths,which):
    first=(h.fch1+h.foff*r.first)*1e6
    step=h.foff*1.e6
    _,sigma=normalize(y)
    clipped=0
    for k in which:
        rates=tracks[k,0]
        ch=(frequencies*rates[1]-first)/step
        spread=abs(rates[2]-rates[0])*frequencies/step
        pix=np.rint(ch).astype(int)
        idx=pix[:,None]+np.arange(-12,13)
        assert np.min(np.diff(pix))>25 and idx.min()>=0 and idx.max()<len(y)
        shape=line(idx-ch[:,None],spread[:,None],.8)
        out=y[idx]-(depths*sigma[pix])[:,None]*shape
        clipped+=int((out<0.).sum())
        y[idx]=np.maximum(0.,out)
    return y,clipped

def main():
    q=pairs()
    masks=pd.read_csv(ROOT/"forecast.csv")
    tracks=forecast16(q)
    rng=np.random.default_rng(2026121506)
    amps=np.array([0.,.125,.25,.5,.75,1.,1.5,2.])
    depths=rng.permutation(np.tile(amps,48))
    idx=np.round(np.linspace(900,len(OFFSETS)-901,len(depths))).astype(int)+rng.integers(-45,46,len(depths))
    with np.load(EXTRA/"total_0.npz") as f:raw0=f["total"]
    with np.load(EXTRA/"total_1.npz") as f:raw1=f["total"]
    null=np.mean(np.stack([raw0,raw1])[:,2,:2],axis=(0,1))
    records=[]
    for mode,which in [("inertial_only",[0]),("both_frames",[0,1])]:
        spectra=[];clipped=0
        for band in [0,1]:
            g=masks[masks.band==band].reset_index(drop=True)
            data=[]
            for i,r in enumerate(g.itertuples()):
                h=q.iloc[i]
                assert h.key==r.key
                track=tracks[:,band,i]
                y=np.load(EXTRA/f"{r.key}_{r.band}.npy")
                if r.source.endswith("_S"):
                    f=2*r.anchor_hz+OFFSETS[idx]
                    y,loss=altered(y,r,h,track,f,depths,which)
                    clipped+=loss
                data.append(score_scan(r,h,track,power=y[None,:]))
            spectra.append(combine(g,np.stack(data))[0])
        a=np.mean(np.stack(spectra)[:,:,:2],axis=(0,2))
        for j,k in enumerate(idx):
            tail=float(np.mean(null<=a[2,k]))
            records.append(dict(hypothesis=mode,offset_hz=OFFSETS[k],depth=depths[j],
                    target=a[0,k],reference=a[1,k],contrast=a[2,k],lower_fraction=tail,
                    passes=(a[0,k]<0 and tail<=.05),clipped_pixels_run=clipped))
    data=pd.DataFrame(records)
    out=data.groupby(["hypothesis","depth"],as_index=False).agg(
                  n=("passes","size"),passes=("passes","sum"),clipped_pixels_run=("clipped_pixels_run","max"))
    print(out.pivot(index="hypothesis",columns="depth",values="passes").to_string(),flush=True)
    data.to_csv(ROOT/"notches.csv",index=False,lineterminator="\n")
    out.to_csv(ROOT/"notch_sensitivity.csv",index=False,lineterminator="\n")
if __name__=="__main__":main()
