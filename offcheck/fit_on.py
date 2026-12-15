"""Fit three ON scans per candidate without using comparison-scan powers."""
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from scipy.optimize import minimize
from archive_index import read,ROOT

ON=[0,2,4]
DRIFTS=[1.11,-.44,-.05,-.11,-.11,-.18,.10,-.126]
LIMITS=[(.30,2.1),(.1,.85),(.01,.38),(.03,.34),(.03,.34),(.03,.45),(.01,.30),(.03,.34)]
TIME=np.arange(16)-7.5

def stabilize(a):
    """WH cube-root transform, then suppress structure wider than the line."""
    y=np.cbrt(a.astype(float)/np.median(a,axis=-1,keepdims=True))
    lo,hi=np.percentile(y,[25,75],axis=-1,keepdims=True)
    y=(y-1.)*1.34898/(hi-lo)
    return y-gaussian_filter1d(np.clip(y,-3.,3.),35,axis=-1)

def standardized(x):
    mu=np.median(x)
    return (x-mu)/(1.4826*np.median(abs(x-mu)))

def seed(z,rates):
    # A shift-and-add Hough map. Each row is smoothed in the frequency
    # direction to approximate one integration's drift smear.
    best=[]
    v=7*np.arcsinh(z/7)
    for speed in rates:
        sigma=np.hypot(.58,speed/np.sqrt(12))
        p=gaussian_filter1d(v,sigma,axis=-1,mode='nearest')
        for orient in [1,-1]:
            delta=TIME*orient*speed
            start=np.floor(delta).astype(int)
            rem=delta-start
            width=int(np.ceil(abs(delta).max()+4*sigma+1))
            y=np.zeros(4096-2*width)
            for u,row,alpha in zip(start,p,rem):
                j=width+u
                y+=row[j:j+len(y)]*(1-alpha)+row[j+1:j+1+len(y)]*alpha
            score=standardized(y)
            i=score.argmax()
            best.append((score[i],i+width,orient*speed))
    return max(best)

def fine(z,center,speed):
    lo=max(0,int(center-abs(speed)*8-36))
    hi=min(4096,int(center+abs(speed)*8+36))
    v=7*np.arcsinh(z[:,lo:hi]/7)
    xx=np.arange(lo,hi)[None,:]
    def loss(p):
        x,k,s=p
        w=np.exp(-.5*((xx-x-TIME[:,None]*k)/s)**2)
        return -(w*v).sum()/np.sqrt((w*w).sum()+1.e-12)
    sigma=np.hypot(.6,speed/np.sqrt(12))
    p=minimize(loss,[center,speed,sigma],method='L-BFGS-B',
        bounds=[(center-4,center+4),(speed-.4,speed+.4),
                (max(.42,sigma*.65),sigma*2.15)])
    return (*p.x,-p.fun)

def fit():
    frames,meta=read()
    rows=[]
    for key,h in meta.groupby('candidate'):
        index=int(key[-1])-1
        r=h.iloc[0]
        sf=r.tsamp/r.channel_hz
        rates=np.arange(LIMITS[index][0]*sf,LIMITS[index][1]*sf+.025,.07)
        for i in ON:
            z=stabilize(frames[key][i])
            snr,c,v=seed(z,rates)
            center,speed,sig,peak=fine(z,c,v)
            rows.append(dict(candidate=key,scan=i,source=h.iloc[i].source,
                center_time=h.iloc[i].start_seconds+8*r.tsamp,channel=center,drift_bins=speed,
                width_bins=sig,seed_score=snr,fit_score=peak,
                center_MHz=r.low_MHz+(center+1)*r.channel_hz*1e-6,
                drift_Hz_s=speed/sf,published_Hz_s=DRIFTS[index]))
    result=pd.DataFrame(rows)
    result.to_csv(ROOT/'on_fits.csv',index=False,float_format='%.14g')
    print(result.round(4).to_string(index=False))

if __name__=='__main__':
    fit()
