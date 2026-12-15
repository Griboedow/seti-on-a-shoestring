"""One fixed dip train in two smear banks and direct stellar images."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):
    os.environ[key]='1'

import numpy as np
import pandas as pd
from scipy.interpolate import BSpline
from scipy.linalg import qr
from retrieve import ROOT, SCR

def design(a):
    t = a['TIME'].copy()
    i = np.arange(len(t))
    measured = np.isfinite(t)
    dt = float(a['dt'])
    t[~measured] = np.interp(i[~measured],i[measured],t[measured] - i[measured]*dt) + dt*i[~measured]
    events = pd.read_csv(ROOT/'events.csv')
    assert len(events)==28 and np.all(np.diff(a['CADENCENO'])==1)
    h = np.zeros(len(t))
    for row in events.itertuples():
        w = row.duration_hours/48
        h += row.depth_ppm*1.e-6*np.maximum(0,np.minimum(t+dt/2,row.bkjd+w)-np.maximum(t-dt/2,row.bkjd-w))/dt
    x,y = a['POS_CORR1'].copy(),a['POS_CORR2'].copy()
    valid = (a['QUALITY']==0)&measured&np.isfinite(x+y+a['virtual']+a['masked'])&(a['direct']>0)
    x = x[valid]/0.1
    y = y[valid]/0.1
    time = t[valid]
    knots = np.r_[[t.min()]*4,np.arange(t.min()+1,t.max(),1),[t.max()]*4]
    poly = [x**k*y**(p-k) for p in (1,2,3) for k in range(p+1)]
    poly += [v*(time-time.mean())/40 for v in (x,y)]
    X = np.column_stack([BSpline.design_matrix(time,knots,3).toarray()]+poly)
    return t,h,valid,X

def orth(X):
    Q,R,_ = qr(X,mode='economic',pivoting=True)
    return Q[:,abs(R.diagonal())>np.max(abs(R.diagonal()))*1.e-11]

def trim(y,Q):
    r = y-Q@(Q.T@y)
    m = np.median(r)
    return np.abs(r-m)<=6*mad(r)

def mad(x):
    return float(np.median(np.abs(x-np.median(x)))*1.4826)

def shifts(x,h):
    return np.fft.irfft(np.fft.rfft(x,axis=0)*np.conj(np.fft.rfft(h))[:,None],n=len(h),axis=0)

def fit(name,y,unit,h,valid,X):
    # Positive scales mean missing light. Work in units of one complete target.
    z = -y[valid]/unit
    keep = trim(z,orth(X))
    idx = np.flatnonzero(valid)[keep]
    Q = orth(X[keep])
    e = z[keep]-Q@(Q.T@z[keep])
    m = np.zeros(len(h))
    m[idx] = 1
    a = np.zeros((len(h),Q.shape[1]+1))
    a[idx,0] = e
    a[idx,1:] = Q
    b = shifts(a,h)
    power = shifts(m[:,None],h*h).ravel()
    ok = power >= power[0]*0.5
    norm = np.sqrt(np.maximum(0,power-(b[:,1:]**2).sum(axis=1)))
    ok &= norm>0
    score = np.divide(b[:,0],norm,out=np.full_like(norm,np.nan),where=norm>0)
    coef = np.divide(score,norm,out=np.full_like(norm,np.nan),where=norm>0)
    assert np.isclose(score[0], e@h[idx]/np.linalg.norm(h[idx]-Q@(Q.T@h[idx])),rtol=1.e-6,atol=1.e-13)
    rank = (score[ok]>=score[0]).mean()
    tabs = pd.DataFrame(dict(shift=np.arange(len(h)),eligible=ok,score_ppm=score*1.e6,scale=coef,template_norm=norm))
    # Blind to any single shift outside the actual placement, use evenly spaced positions.
    possible = np.flatnonzero(ok & (np.arange(len(h))>0))
    control = possible[np.linspace(0,len(possible)-1,256).astype(int)]
    threshold = np.sort(score[ok])[-int(np.floor(0.01*ok.sum()))]
    info = dict(series=name,n=len(idx),n_overlap=int((h[idx]>0).sum()),count_unit=float(unit),
                noise_ppm=mad(e)*1.e6,eligible=int(ok.sum()),scale=coef[0],score_ppm=score[0]*1.e6,
                scatter_at_zero=mad(score[ok])/norm[0],empirical_rank=rank,threshold_ppm=threshold*1.e6)
    injections = []
    for k in (0,1,3,10):
        # Linearized response with the mask fixed at the actual data fit.
        s = score[control]+k*norm[control]
        info[f'hits_{k}'] = int((s>=threshold).sum())
        for j, v in zip(control,s):
            injections.append(dict(series=name,shift=j,multiplier=k,score_ppm=v*1.e6,pass_threshold=int(v>=threshold)))
    residual = np.full(len(h),np.nan)
    residual[idx]=e
    return info,tabs,pd.DataFrame(injections),residual

def main():
    a = dict(np.load(SCR/'joined.npz'))
    t,h,valid,X=design(a)
    results, injected = [], []
    u = float(a['factor']*np.median(a['centre'][valid]))
    raw = float(a['t_exp']/a['gain']*np.median(a['direct'][valid]))
    residuals = dict(t=t,h=h)
    series = {'joint':(a['masked']+a['virtual'],2*u),'masked':(a['masked'],u),'virtual':(a['virtual'],u),
              'target':(a['direct'],np.median(a['direct'][valid])),'target_raw':(a['direct_raw'],raw)}
    for name,(y,unit) in series.items():
        info,tabs,inj,res = fit(name,y,unit,h,valid,X)
        results.append(info)
        injected.append(inj)
        residuals[name]=res
        if name=='joint':
            tabs.to_csv(ROOT/'offsets.csv',index=False,float_format='%.10g')
    np.savez_compressed(SCR/'residuals.npz',**residuals)
    report = pd.DataFrame(results)
    report.to_csv(ROOT/'results.csv',index=False,float_format='%.10g')
    pd.concat(injected).to_csv(ROOT/'inject.csv',index=False,float_format='%.10g')
    print(report.round(5).to_string(index=False))

if __name__ == '__main__':
    main()
