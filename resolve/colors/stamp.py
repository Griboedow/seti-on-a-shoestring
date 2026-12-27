"""Audit the high-leverage frame and its field outlier using original pixels."""
from field import TARGET
from pixels import ROOT,reader,MARCH,np,pd
from extract import BAD,weight

OUTLIER="J060532.58+604026.4"


if __name__=="__main__":
    d=pd.read_csv(ROOT/"apertures.csv.gz")
    rows=[]
    for f in MARCH.itertuples():
        im,mask,_=reader(f)
        for star in [OUTLIER,TARGET]:
            row=d[(d.designation==star)&(d["index"]==f.Index)]
            if row.empty:continue
            r=row.iloc[0]
            x,y=int(round(r.x)),int(round(r.y))
            iy,ix=np.mgrid[y-5:y+6,x-5:x+6]
            a=im[iy,ix].astype(float)
            flags=mask[iy,ix]
            good=((flags&BAD)==0)&np.isfinite(a)
            radius=np.hypot(ix-r.x,iy-r.y)
            w=weight(ix-r.x,iy-r.y,3.5)
            b=np.where(good&(w>0),a-r.sky,-np.inf)
            loc=np.unravel_index(b.argmax(),b.shape)
            flux=np.sum(w[good]*(a[good]-r.sky))
            rows.append(dict(star=star,scan=f.scan_id,frame=f.frame_num,aperture=flux,
                core_peak=b[loc],sky=r.sky,peak_over_sky=b[loc]/r.sky,
                share=b[loc]/flux,offset=radius[loc],flags=flags[loc]))
    summary=pd.DataFrame(rows)
    summary.to_csv(ROOT/"shapes.csv",index=False,float_format="%.9g")
    for star,h in summary.groupby("star"):
        print(star)
        print(h[h.scan=="02766a"].to_string(index=False))
        print(h[h.scan!="02766a"][["aperture","peak_over_sky","share","offset"]].agg(
            ["min","median","max"]).to_string())
