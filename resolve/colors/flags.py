"""Determine bit-27 and bit-28 intersections with native 3.5-pixel sums."""
from pixels import ROOT,reader,MARCH,np,pd
from extract import weight,load,FRAMES
from compare import tables


if __name__=="__main__":
    d2,d3=tables()
    # Include the September W2 visit for both-season sensitivity.
    d2=pd.read_csv(ROOT.parent/"detector/apertures.csv.gz")
    rows=[]
    for band,data,frames,loader in [(2,d2,FRAMES,load),(3,d3,MARCH,reader)]:
        for f in frames.itertuples():
            im,m,_=loader(f)
            q=data[data["index"]==f.Index].copy()
            x=q.x.to_numpy()[:,None,None]
            y=q.y.to_numpy()[:,None,None]
            u=x.round().astype(int)+np.arange(-5,6)[None,None,:]
            v=y.round().astype(int)+np.arange(-5,6)[None,:,None]
            w=weight(u-x,v-y,3.5)
            flags=m[v,u]
            q["band"]=band
            q["spike_already_bad"]=(((flags&(1<<28))>0)&(w>0)&
                    (((flags&((1<<19)-1))!=0)|~np.isfinite(im[v,u]))).sum(axis=(1,2))
            for b in [27,28]:
                q[f"bit{b}"]=((w>0)&((flags&(1<<b))>0)).sum(axis=(1,2))
            rows.append(q[["band","index","designation","role","bit27","bit28","spike_already_bad"]])
    g=pd.concat(rows)
    print(g.groupby(["band","role"])[["bit27","bit28"]].sum())
    print(g[(g.role=="target")&(g.bit27+g.bit28>0)].to_string(index=False))
    g[g.bit27+g.bit28>0].to_csv(ROOT/"flags.csv",index=False)
