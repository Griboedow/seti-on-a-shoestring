"""Post-selection diagnostic for clipping of very bright reference spectra."""
from remote_clock import *
def centroids(path,cat_freq,cat_rate):
    with np.load(path) as a:
        f=1.e6*a['freq'];y=normalize(a['power']);dt=float(a['step'])
    t=(np.arange(16)+.5)*dt
    zero=cat_freq+cat_rate*t
    r=f[None,:]-zero[:,None]
    local=abs(r)<60
    w=np.maximum(y-3.,0)*local
    ok=w.sum(axis=1)>0
    assert ok.sum()>=8
    residual=(r*w).sum(axis=1)[ok]/w.sum(axis=1)[ok]
    # Each usable time bin contributes one centroid regardless of its power.
    b,c=np.polyfit(t[ok],residual,1)
    rms=np.mean((residual-b*t[ok]-c)**2)**.5
    return cat_freq+c,cat_rate+b,rms,np.mean(np.sum((y>20)&local,axis=1)),np.median(np.max(y*local,axis=1)),int(ok.sum())
def main():
    q,d,m=matches()
    frames,_=read()
    target=pd.read_csv(ROOT/'tracks.csv')
    ext=pd.read_csv(ROOT/'extension_test.csv')
    first=pd.read_csv(ROOT/'anchor_test.csv');first['candidate']='mlc6'
    rr=pd.concat([first,ext],ignore_index=True)
    records=[]
    for z in rr.itertuples():
        name=z.candidate
        r=q[(q.candidate==name)&(q.scan==z.scan)].iloc[0]
        base='mlc4' if name=='mlc5' else name
        path=SCR/(f'anchor{z.scan}.npz' if name=='mlc6' else f'anchor_{base}_{z.scan}.npz')
        anchor,rate,rms,clipped,top,nfit=centroids(path,z.catalogue_hz,z.catalogue_drift)
        ratio=NOMINAL[name]/1375.
        fp,vp=anchor*ratio,rate*ratio
        state=measure(frames[name][r.scan],r,fp,vp)
        row=dict(candidate=name,scan=z.scan,source=z.source,frequency=fp,slope=vp,
              rms_hz=rms,mean_clipped=clipped,peak_mad=top,n_centroids=nfit,**state)
        if z.scan%2==0:
            t=target[(target.scan==r.scan)&(target.candidate==name)].iloc[0]
            row.update(mid_error_hz=fp+vp*r.tsamp*8-(r.mid_MHz*1.e6+t.offset),drift_error=vp-t.slope)
        records.append(row)
    a=pd.DataFrame(records).sort_values(['candidate','scan'])
    a.to_csv(ROOT/'bright.csv',index=False)
    print(a[['candidate','scan','mean_clipped','peak_mad','mid_error_hz','drift_error','z','higher','trials']].round(3).to_string(index=False))
if __name__=='__main__':main()
