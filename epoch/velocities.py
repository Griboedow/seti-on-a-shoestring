"""Cross-correlate the photospheric spectrum outside the three calcium lines."""
from pathlib import Path
import numpy as np
import pandas as pd
import sys
from scipy.ndimage import gaussian_filter1d
from scipy.interpolate import CubicSpline
from scipy.optimize import minimize_scalar

ROOT=Path(__file__).resolve().parent
sys.path.insert(0,str(ROOT.parent/'chromosphere'))
from sources import gaia, WAVE, CA, C, T0, P, phase, tracks, CACHE, TABLE_QUERY, WINTERS, download

def ground():
    path=download('rvwinter.tsv',WINTERS,TABLE_QUERY)
    values=np.array([r.split('\t')[1:4] for r in path.read_text(encoding='utf-8').splitlines() if r.startswith('LHS 1817')],float)
    assert len(values)==24
    q=pd.DataFrame(values,columns=['bjd','rv','err']).sort_values('bjd').reset_index(drop=True)
    q['group']=(q.bjd.diff()>1).cumsum()+1
    q['reference']=tracks(phase(q.bjd))[0]
    q.to_csv(ROOT/'ground.csv',index=False,float_format='%.14g')
    return q

def prepare(f):
    spectra=[]
    for row in f:
        good=np.isfinite(row)
        assert np.isfinite(row[30:-30]).all()
        w=WAVE[good]
        smooth=gaussian_filter1d(np.clip(row[good],.65,1.35),12)
        # Interpolate the high S/N median template, retaining the native
        # samples of the spectrum being measured at each test velocity.
        spectra.append(CubicSpline(w,row[good]-smooth,extrapolate=False))
    return spectra

def quality(w):
    return (w>847.0)&(w<869.)&(np.min(abs(w[:,None]/CA-1)*C,axis=1)>300.)

def comparison(spec,template,v0,cut,known):
    # Choose bands at nominal rest wavelengths. The common edge guard
    # covers the complete grid including a known artificial velocity shift.
    w=WAVE/(1+v0/C)
    mask=quality(w)&cut
    wave=WAVE[mask]
    z=spec(wave/(1+known/C))
    assert np.isfinite(z).all()
    z=z-z.mean()
    def cc(residual):
        ref=template(wave/(1+(v0+np.asarray(residual)[...,None])/C))
        ref-=ref.mean(axis=-1,keepdims=True)
        return (ref*z).sum(axis=-1)/np.sqrt((ref*ref).sum(axis=-1)*(z@z))
    grid=np.arange(-60.,60.1,2.)
    c=cc(grid)
    assert np.isfinite(c).all()
    k=int(np.argmax(c))
    result=minimize_scalar(lambda r:-cc(r),bounds=(max(-60,grid[k]-2),min(60,grid[k]+2)),method='bounded')
    dv=float(result.x)
    return v0+dv,float(-result.fun),len(wave),abs(dv)>59.9

def main():
    q=ground()
    print('ground',len(q),q.group.nunique(),np.std(q.rv-q.reference))
    t,f,ids,n=gaia()
    ref=pd.read_csv(ROOT.parent/'chromosphere'/'epochs.csv')
    assert np.array_equal(ref.transit_id,ids)
    g=ref.group.to_numpy()
    r=tracks(phase(t))[0]
    spec=prepare(f)
    # A finer grid is used only for the template, never to multiply the data.
    fine=np.linspace(846.50,869.50,2301)
    arr=np.array([s(fine*(1+v/C)) for v,s in zip(r,spec)])
    rng=np.random.default_rng(625418)
    added=rng.uniform(-30.,30.,len(t))
    records=[]
    for j in np.unique(g):
        template=np.nanmedian(arr[g!=j],axis=0)
        ok=np.isfinite(template)
        T=CubicSpline(fine[ok],template[ok],extrapolate=False)
        for i in np.flatnonzero(g==j):
            rec=dict(transit_id=ids[i],bjd=t[i],group=g[i],reference=r[i],added=added[i])
            w=WAVE/(1+r[i]/C)
            for key,cut,shift in [('rv',w>0,0.),('blue',w<858,0.),('red',w>=858,0.),('injected',w>0,added[i])]:
                result=comparison(spec[i],T,r[i],cut,shift)
                rec.update({key+s:x for s,x in zip(['','_cc','_n','_boundary'],result)})
            records.append(rec)
    a=pd.DataFrame(records).sort_values('bjd')
    a['error_injected']=a.injected-a.rv-a.added*(1+a.rv/C)
    print(a[['rv_cc','blue_cc','red_cc','error_injected']].describe().round(4).to_string())
    for k in ['rv','blue','red','injected']:
        diff=a[k]-a.reference
        print(k,'range',np.round(np.percentile(diff,[0,16,50,84,100]),3),a[k+'_boundary'].sum())
    a.to_csv(ROOT/'velocities.csv',index=False,float_format='%.16g')

if __name__=='__main__':main()
