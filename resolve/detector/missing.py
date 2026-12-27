"""Estimate only off-center losses from independent unsaturated calibration stars."""
from scipy.spatial import cKDTree

from extract import ROOT,FRAMES,SAT,BAD,RADII,load,weight,normal,pd,np,gzip


def stamps(data,frames=FRAMES,reader=load):
    x=data.x.to_numpy()[:,None,None]
    y=data.y.to_numpy()[:,None,None]
    ix=x.round().astype(int)+np.arange(-6,7)[None,None,:]
    iy=y.round().astype(int)+np.arange(-6,7)[None,:,None]
    dx,dy=np.broadcast_arrays(ix-x,iy-y)
    pixels=np.empty_like(dx)
    flags=np.empty(dx.shape,dtype=np.int64)
    for row in frames.itertuples():
        i=data["index"].to_numpy()==row.Index
        im,m,_=reader(row)
        pixels[i]=im[iy[i],ix[i]]
        flags[i]=m[iy[i],ix[i]]
    bad=((flags&BAD)!=0)|~np.isfinite(pixels)
    sat=(flags&SAT)!=0
    return dx,dy,pixels-data.sky.to_numpy()[:,None,None],bad,sat


def correction(data,stamps,r,run,checks,fwhm=2.3):
    dx,dy,pix,bad,sat=stamps
    shape=dx.shape
    w=weight(dx,dy,r)
    active=w>0
    inside=bad&active
    sums=data[f"sum{r}"].to_numpy()
    season=(data.run==run).to_numpy()
    cal=season&np.isfinite(sums)&(data.role.to_numpy()=="cal")
    use=cal[:,None,None]&active
    tree=cKDTree(np.c_[dx[use],dy[use]])
    trained=(pix/np.where(cal,sums,1)[:,None,None])[use]
    # Compute local predictions only where needed, including held-out checks.
    test=season&np.isfinite(sums)&(data.role.to_numpy()=="test")
    required=(season[:,None,None]&inside)|(test[:,None,None]&active)
    frac=np.zeros(shape)
    idx=tree.query(np.c_[dx[required],dy[required]],k=25)[1]
    frac[required]=np.maximum(0,np.median(trained[idx],axis=1))*w[required]
    central=(dx**2+dy**2)<1.5**2
    unit=normal(dx,fwhm)*normal(dy,fwhm)*w
    totals=np.where(bad,0.,pix)*w

    def apply(i,holes):
        loss=np.sum(frac[i]*holes,axis=(1,2))
        keep=~(holes&central[i]).any(axis=(1,2))&(loss<=.05)
        counts=np.sum(totals[i]*(~holes),axis=(1,2))/(1-loss)
        gain=np.sum(unit[i]*(~holes),axis=(1,2))/(1-loss)
        return counts,gain,loss,keep

    for j in np.flatnonzero(season&(data.role=="target")&inside.any(axis=(1,2))):
        imposed=inside[j]&active[test]
        estimate,_,loss,keep=apply(test,imposed)
        base=sums[test]
        true_loss=1-np.sum(totals[test]*(~imposed),axis=(1,2))/base
        idx=np.flatnonzero(test)
        for k in np.flatnonzero(keep&(true_loss>0)):
            checks.append(dict(run=run,radius=r,defect=data["index"].iloc[j],
                               index=data["index"].iloc[idx[k]],
                               control=data.designation.iloc[idx[k]],
                               lost=true_loss[k],predicted=loss[k],error=estimate[k]/base[k]-1))
    counts,gain,loss,keep=apply(season,inside[season])
    keep&=~(sat[season]&active[season]).any(axis=(1,2))
    keep&=(data.nsky.to_numpy()[season]>=100)&(counts>0)
    clean=np.isfinite(sums[season])
    np.testing.assert_allclose(counts[clean],sums[season][clean],rtol=3e-7)
    return np.where(keep,counts,np.nan),gain,loss


if __name__=="__main__":
    d=pd.read_csv(ROOT/"apertures.csv.gz").merge(FRAMES[["run"]],left_on="index",right_index=True)
    s=stamps(d)
    checks=[]
    rows=[]
    for run in FRAMES.run.unique():
        for r in RADII:
            values=correction(d,s,r,run,checks)
            for k,v in zip(["corrected","unit","loss"],values):
                d.loc[d.run==run,f"{k}{r}"]=v
    c=pd.DataFrame(checks)
    print(c.groupby(["run","radius"]).error.agg(["size",lambda u:abs(u).quantile(.9)]))
    print(d[d.role=="target"].groupby("run").count().filter(regex="corrected"))
    reduced=d.filter(regex="^(index|designation|corrected|unit|loss)")
    for name,table in [("filled",reduced),("defects",c)]:
        data=table.to_csv(index=False,float_format="%.11g").encode()
        (ROOT/f"{name}.csv.gz").write_bytes(gzip.compress(data,mtime=0))
