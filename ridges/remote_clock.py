"""Predict five local signals from other, widely separated catalogue lines."""
from tracks import normalize,projection,scale,times,score
from catalogue import matches
from read_archive import *
NOMINAL={'mlc4':1373.,'mlc5':1377.,'mlc6':1435.9375,'mlc7':1487.5,'mlc8':1725.}
def groups(d,nom):
    t=d.copy()
    t['harmonic']=np.rint(t.freq/12.5e6).astype(int)
    t['ppm']=(t.freq/(12.5e6*t.harmonic)-1)*1.e6
    t['ppb']=t.drift/t.freq*1.e9
    t=t[(abs(t.freq-nom*1.e6)>10.e6)&(~t.freq.between(1200e6,1350e6))&
        (abs(t.ppm)<=50)&(abs(t.drift)>.005)&(t.snr>=20)].copy()
    cand=[]
    while len(t)>=3:
        p=t.ppm.values;v=t.ppb.values
        near=(abs(p[:,None]-p)<.009)&(abs(v[:,None]-v)<.026)
        h=t.harmonic.to_numpy()
        n=np.array([len(np.unique(h[g])) for g in near])
        if n.max()<3:break
        j=np.argmax(n+.25*near.mean(axis=1))
        g=t[near[j]].sort_values('snr',ascending=False).drop_duplicates('harmonic')
        center=g.ppm.median();dr=g.ppb.median()
        # Smooth fractional drift at scan start, using a distinct row for
        # each harmonic. Guard against counting a row in two families.
        cand.append(dict(n=len(g),ppm=center,ppb=dr,scatter_hz=(g.ppm-center).abs().median()*nom,
            rate_scale=(g.ppb-dr).abs().median()*nom/1000,max_snr=g.snr.max(),
            harmonics=' '.join(map(str,sorted(g.harmonic))),rows=' '.join(map(str,g.row))))
        t=t[(abs(t.ppm-center)>.018)|(abs(t.ppb-dr)>.044)]
    return sorted(cand,key=lambda g:(-g['n'],g['scatter_hz']))
def measure(a,r,f,v):
    c=2047+(f-r.mid_MHz*1.e6+v*(times(r)-r.start_seconds))/r.channel_hz
    z=np.clip(normalize(a),-4,9)
    shifts,x,_=projection(z,c,scale(v,r.tsamp,r.channel_hz))
    if 0 not in shifts:return dict(status='outside')
    j=np.where(shifts==0)[0][0]
    p=x.sum(0)
    return dict(status='covered',z=score(p)[j],rank=np.mean(p>=p[j]),higher=int(np.sum(p>=p[j])),trials=len(p),
           top_shift=shifts[np.argmax(p)]*r.channel_hz,positive_rows=int((x[:,j]>0).sum()))
def main():
    q,d,m=matches()
    frames,_=read()
    target=pd.read_csv(ROOT/'tracks.csv')
    allrows=[];results=[]
    for name,nom in NOMINAL.items():
        t=target[target.candidate==name]
        mids=t.mid.to_numpy()
        on_ppm=((t.center_MHz+t.offset/1.e6)/nom-1).to_numpy()*1.e6
        for r in q[q.candidate==name].itertuples():
            # Only to choose between families. Estimate the scale at scan
            # start from neighbouring target scans and exclude crossings.
            i=int(np.clip(np.searchsorted(mids,r.start_seconds)-1,0,1))
            frac=(r.start_seconds-mids[i])/(mids[i+1]-mids[i])
            guess=(1-frac)*on_ppm[i]+frac*on_ppm[i+1]
            g=groups(d[d.scan==r.other_scan],nom)
            base=dict(candidate=name,source=r.source,scan=r.scan,gbt_scan=r.other_scan,tstart=r.tstart,
                   family_count=len(g),nominal_MHz=nom,selector_ppm=guess)
            for k,x in enumerate(g):
                allrows.append(dict(**base,order=k+1,**x))
            for method in ('nearest','largest'):
                if not g:
                    results.append(dict(**base,method=method,status='absent'))
                    continue
                j=0 if method=='largest' else int(np.argmin([abs(x['ppm']-guess) for x in g]))
                b=g[j]
                f=nom*(1.e6+b['ppm'])
                v=nom*b['ppb']/1000
                state=measure(frames[name][r.scan],r,f,v)
                out=dict(**base,**state,method=method,order=j+1,frequency=f,drift=v,n=b['n'],
                         separation_hz=(b['ppm']-guess)*nom)
                if r.scan%2==0:
                    u=t[t.scan==r.scan].iloc[0]
                    out.update(mid_error_hz=f+v*r.tsamp*8-(r.mid_MHz*1.e6+u.bin*u.hz-2047*u.hz),
                        drift_error=v-u.slope)
                results.append(out)
    x=pd.DataFrame(results)
    a=pd.DataFrame(allrows)
    a.to_csv(ROOT/'families.csv',index=False)
    x.to_csv(ROOT/'remote.csv',index=False)
    for name,g in x[x.method=='nearest'].groupby('candidate'):
        print(name)
        print(g[['scan','family_count','order','n','separation_hz','mid_error_hz','drift_error','z','rank']].round(4).to_string(index=False))
if __name__=='__main__':main()
