"""Calibrate W/T only out of transit, always holding out a contiguous tenth."""
from pathlib import Path
import sys
ROOT = Path(__file__).resolve().parent
SCR = ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'smear'))
import measure as m
from retrieve import paths
from astropy.io import fits
from scipy.ndimage import maximum_filter1d
from scipy.linalg import eigh
from itertools import combinations_with_replacement
import numpy as np
import pandas as pd
import json

def inputs():
    a = dict(np.load(m.SCR/'joined.npz'))
    t,h,good,X = m.design(a)
    with fits.open(paths['target']) as f:
        c = f[1].header['1CRV5P'] + np.arange(12)
        P = np.nan_to_num(f[1].data['FLUX'].astype(float))
    T = P.sum(axis=(1,2))
    assert np.allclose(T[good],a['direct'][good])
    W = P[:,:,c!=550].copy()
    assert W.shape[2]==11 and c[7]==550
    f = W.sum(axis=(1,2))
    assert np.all(f[good]>0)
    off = maximum_filter1d(h,size=5,mode='constant')==0
    folds = np.arange(len(t))*10//len(t)
    Z = np.column_stack((a['POS_CORR1'],a['POS_CORR2'],(t-t.mean())/44))
    return t,h,good,X,T,W,off,folds,Z

def polynomial(Z,d,first=1):
    return np.column_stack([np.prod(Z[:,p],axis=1) for r in range(first,d+1)
                            for p in combinations_with_replacement(range(Z.shape[1]),r)])

def features(W,Z):
    shape = W/W.sum(axis=(1,2))[:,None,None]
    pix = shape.reshape(len(W),-1)
    # First moments exclude ALL of column 550, including its unsaturated ends.
    col = shape.sum(axis=1)
    row = shape.sum(axis=2)
    left = col[:,:7]
    right = col[:,7:]
    wt = np.arange(12,dtype=float)-6
    L = left.sum(axis=1)
    R = right.sum(axis=1)
    cy = row@wt
    # Wing shape proxies for motion, smooth position response and PSF width.
    basic = np.column_stack((L-.35, cy-.3))
    richer = np.column_stack((basic, (row@(wt**2)-cy**2)-1.0,
                    col[:,5]+col[:,8]-.1, (shape[:,:,:7].sum(axis=2)@wt)/L-(shape[:,:,7:].sum(axis=2)@wt)/R))
    c = np.column_stack((pix,row,col))
    return {'external':polynomial(Z,4),
            'moments':np.column_stack((polynomial(basic,6),polynomial(Z,3),c)),
            'shape':np.column_stack((polynomial(richer,4),polynomial(Z,3),c)),
            'wing_only':np.column_stack((polynomial(richer,4),c)),
            'coupled':np.column_stack((polynomial(np.column_stack((richer,Z)),3),polynomial(basic,6,4),c))}

def regress(A,y,train,test,alphas):
    # Standardize on the training block complement only.
    a,b = A[train].copy(),A[test].copy()
    shift = a.mean(axis=0)
    std = a.std(axis=0)
    keep = std>1.e-14
    a = ((a-shift)[:,keep]/std[keep])
    b = ((b-shift)[:,keep]/std[keep])
    d,v = eigh(a.T@a)
    m0 = y[train].mean()
    rhs = v.T@(a.T@(y[train]-m0))
    coeff = v@(rhs[:,None]/(np.maximum(0,d)[:,None]+alphas[None,:]))
    return b@coeff+m0

def predict(W,Z,T,val,idx,fold,off):
    flux = W.sum(axis=(1,2))
    label = np.log(flux/T)
    y = np.where(off,label,np.nan)
    results,models = [],{}
    alphas = np.array([1.e-6,1.e-4,.01,1.,100.])
    for name,F in features(W,Z).items():
        pred = np.full((len(W),len(alphas)),np.nan)
        for block in range(10):
            test = fold==block
            edges = np.flatnonzero(val==block)
            train = ((idx<edges[0]-2)|(idx>edges[-1]+2)) & off
            assert np.all(off[train]) and not np.any(test&train)
            pred[test] = regress(F,y,train,test,alphas)
        assert np.isfinite(pred).all()
        for j,gamma in enumerate(alphas):
            model = f'{name}_{gamma:g}'
            models[model] = pred[:,j]
            r = (pred[off,j]-y[off])*1.e6
            results.append((model,name,gamma,len(r),m.mad(r),np.percentile(abs(r),95),np.max(abs(r))))
    report = pd.DataFrame(results,columns='model family ridge n_clean mad_ppm p95_abs_ppm max_abs_ppm'.split())
    return report.sort_values('mad_ppm'),models

if __name__ == '__main__':
    t,h,good,X,T,W,off,folds,Z = inputs()
    idx = np.flatnonzero(good)
    report,models = predict(W[good],Z[good],T[good],folds,idx,folds[good],off[good])
    best = report.loc[report.family!='external','model'].iloc[0]
    ext = report.loc[report.family=='external','model'].iloc[0]
    report.to_csv(ROOT/'calibration.csv',index=False,float_format='%.10g')
    (ROOT/'choice.json').write_text(json.dumps(dict(best=best,external=ext),indent=2)+'\n')
    print(report.drop_duplicates('family').round(3).to_string(index=False))
    np.savez_compressed(SCR/'models.npz',**models)
