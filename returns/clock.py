"""Use the strong 1125th harmonic to predict a much weaker 1129th."""
from confirm import *

F0=1124980189.
D0=1128980117.

def three(z,centre):
    i=np.arange(16)[:,None,None]
    idx=centre[:,None,None]+PLACEMENTS[None,:,None]+np.arange(-1,2)
    assert idx.min()>10 and idx.max()<z.shape[1]-11
    return (z[i,idx]-.5*z[i,idx-10]-.5*z[i,idx+10]).sum(axis=2)

def run():
    cases=pd.read_csv(ROOT/'archive.csv').query("star=='HIP54426' and date=='early'")
    res=[]
    rows=[]
    for r in cases.itertuples():
        rec=dict(url=r.url,md5=r.md5,bytes=int(r.bytes))
        f,p,h=remote_h5.cutout(rec,F0*1.e-6,channels=65536,rows=range(16),cache=REMOTE,limit=110_000_000)
        assert h['source_name'].strip().upper()==r.source.upper()
        assert abs(h['tstart']-r.mjd)*86400<1.1
        print(now(),r.source,h['downloaded_bytes'],flush=True)
        f=f*1.e6
        with np.load(SCR/f'HIP54426_early_{r.field}.npz') as u:
            assert h['tstart']==float(u['tstart']) and h['tsamp']==float(u['tsamp'])
            w=u['f']
            z=robust(u['p'])
        x=robust(p)
        I=np.flatnonzero(abs(f-F0)<=1000)
        i=np.arange(16)
        k=I[np.argmax(x[:,I],axis=1)]
        forecast=f[k]*(1129/1125)
        step=(w[-1]-w[0])/(len(w)-1)
        where=np.rint((forecast-w[0])/step).astype(int)
        assert max(abs(w[where]-forecast))<step*.501
        t=(h['tstart']-r.reference_time)*86400+(i+.5)*h['tsamp']
        loc=D0+t*r.rate
        j=np.argmax(np.where(abs(w[None,:]-loc[:,None])<=18,z,-np.inf),axis=1)
        delta=(w[j]-forecast)/step
        q=three(z,where)
        L=q.sum(axis=0)
        res.append(dict(star=r.source,field=r.field,scan=r.scan,measured=(x[i,k]>7).sum(),
                  median_strong=np.median(x[i,k]),jump_hz=np.median(abs(np.diff(f[k]))),
                  one_channel=(abs(delta)<=1).sum(),nearest_plus_one=(abs(j-where)<=1).sum(),
                  positive=(q[:,0]>0).sum(),score=L[0],at_least=(L>=L[0]).sum(),rank=(L>=L[0]).mean(),
                  sha256=hashlib.sha256(p.astype('<f4',copy=False).tobytes()).hexdigest()))
        rows.append(pd.DataFrame(dict(star=r.source,seconds=t,clock_hz=f[k],clock_power=x[i,k],
                 predicted_hz=forecast,weak_peak_hz=w[j],difference_channels=delta,weak_power=z[i,j],
                 predicted_contrast=q[:,0])))
        print({k:v for k,v in res[-1].items() if k!='sha256'},flush=True)
        if h['downloaded_bytes']:time.sleep(2.)
    pd.DataFrame(res).to_csv(ROOT/'clock.csv',index=False,float_format='%.12g')
    pd.concat(rows,ignore_index=True).to_csv(ROOT/'ticks.csv',index=False,float_format='%.16g')

if __name__=='__main__':run()
