"""Diagnostics applied after each split has been analyzed. Do not select a new lag."""
from analyze import ROOT,LAGS,load,collapse,test
import numpy as np,pandas as pd,json,sys
def contrast(x,j):
    # Subtract a fitted local linear trend with a gap around the chosen lag.
    # Near an endpoint this is an extrapolation. Keep the same linear filter
    # for all sources so reversing the sign of a source remains well defined.
    t=LAGS-LAGS[j]
    ok=(abs(t)>=4)&(abs(t)<=12)
    X=np.stack([np.ones(ok.sum()),t[ok]],axis=1)
    return x[:,j]-x[:,ok]@np.linalg.pinv(X)[0]
def toy(d,a):
    # A diluted, unmodeled, one-sided exponential scattering component of
    # a Gaussian pulse. This is a stress test, not a CHIME likelihood.
    dt=np.median(a['dt'])*1000
    time=np.arange(-110,111)*dt
    width=np.maximum(dt/np.sqrt(12),d.width_fitb.to_numpy()*1e3)
    p=np.exp(-.5*(time[None,:]/width[:,None])**2)
    p/=np.linalg.norm(p,axis=1,keepdims=True)
    records=[]
    for tau in [1,3,7,15,30]:
        kernel=np.exp(-np.arange(180)*dt/tau)
        kernel/=kernel.sum()
        q=np.stack([np.convolve(row,kernel,mode='full')[:len(row)] for row in p])
        for frac in [.05,.20]:
            # Catalog S/N sets the illustrative amplitude. An actual refit
            # can absorb part of the tail and shift the apparent pulse center.
            rem=frac*(q-p)*d.snr_fitb.to_numpy()[:,None]
            delta=np.stack([np.sum(rem*(np.roll(p,lag,axis=1)-np.roll(p,-lag,axis=1)),axis=1) for lag in LAGS],axis=1)/np.sqrt(2.)
            mean=collapse(np.clip(delta,-4,4),d.source.to_numpy()).mean(axis=0)
            for lag,y in zip(LAGS,mean):
                records.append(dict(decay_ms=tau,integrated_fraction=frac,lag=int(lag),mean_difference=y))
    return records
def run(split):
    result=json.loads((ROOT/(split+'.json')).read_text())
    j=int(np.flatnonzero(LAGS==result['primary']['lag'])[0])
    d,a,_,_=load(split)
    y=a['score']
    delta=(y[:,:,1]-y[:,:,0])/np.sqrt(2.)
    rows=[]
    for label,valid,values in [
        ('all',np.ones(len(d),bool),np.clip(delta,-4,4)),
        ('narrow',d.width_fitb.to_numpy()<.001,np.clip(delta,-4,4)),
        ('unscattered_fit',d.scat_time.to_numpy()==0,np.clip(delta,-4,4)),
        ('broad_template',a['n_effective']>1000,np.clip(delta,-4,4)),
        ('conservative_clipping',np.ones(len(d),bool),np.clip(delta,-2,2)),
        ('source_sign',np.ones(len(d),bool),np.sign(delta)),
        ('late_raw',np.ones(len(d),bool),np.clip(y[:,:,1],-4,4)),
        ('early_raw',np.ones(len(d),bool),np.clip(y[:,:,0],-4,4))]:
        if valid.sum()<5:continue
        x=collapse(values[valid],d.source.to_numpy()[valid])
        # These probabilities are descriptive on discovery, where j was chosen
        # on the very same data. The label is retained on every output row.
        stats=test(x,j)
        c=contrast(x,j)
        rows.append(dict(subset=label,**stats,local_contrast=c.mean(),contrast_se=c.std(ddof=1)/np.sqrt(len(c)),
                         earlier_mean=x[:,max(0,j-5):j].mean() if j>0 else np.nan,
                         later_mean=x[:,j+1:j+6].mean() if j<len(LAGS)-1 else np.nan))
    pd.DataFrame(rows).to_csv(ROOT/f'{split}_checks.csv',index=False)
    pd.DataFrame(toy(d,a)).to_csv(ROOT/f'{split}_tails.csv',index=False)
    # Inspect the strongest single event using both halves of the band.
    peaks=pd.read_csv(ROOT/f'{split}_peaks.csv')
    details=[]
    for side in [0,1]:
        subset=peaks[peaks.late==side].nlargest(12,'score')
        for r in subset.itertuples():
            i=d.index[d.tns_name==r.name][0]
            knee=np.flatnonzero(LAGS==r.lag)[0]
            num=a['bands'][i,knee,side]
            power=a['bands'][i,knee,2]
            band_z=num/np.sqrt(np.maximum(power,1.e-10))
            for b in range(16):
                details.append(dict(name=r.name,late=side,lag=int(r.lag),band_index=b,
                    weight=power[b]/power.sum(),numerator=num[b],z=band_z[b]))
    pd.DataFrame(details).to_csv(ROOT/f'{split}_bands.csv',index=False)
    print(pd.DataFrame(rows)[['subset','n_src','lag','mean','local_contrast','contrast_se']].round(4).to_string(index=False))
if __name__=='__main__':
    assert sys.argv[1] in ('discovery','validation')
    run(sys.argv[1])
