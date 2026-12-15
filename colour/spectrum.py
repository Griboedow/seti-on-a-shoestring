"""Learn smooth, equal-star control spectra and leave out each control in turn."""
from pathlib import Path
import numpy as np
import pandas as pd
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
ID='1005873614080407296'
INTERVAL={5:(3.90,4.35),6:(4.45,4.98)}
MINIMUM=7

def data():
    return pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
def within(q,det):
    return q[(q.det==det)&q.wave.between(*INTERVAL[det])]
def pool(q,det,limit=20):
    """Accepted DR1 measurements for eligible controls, closest matches first."""
    stars=pd.read_csv(ROOT/'targets.csv',dtype={'id':str}).sort_values('d2')
    ids=stars.loc[stars.id!=ID,'id'].iloc[:limit]
    a=q[(q.id.isin(ids))&(q.release=='dr1')&(q.det==det)&q.accepted]
    n=within(a,det).groupby('id').size()
    return a[a.id.isin(n[n>=MINIMUM].index)].copy()
def spectrum(a,det,bandwidth=.045):
    """Return a callable median Ks-scaled photosphere in mJy at any in-band wavelength.

    One median log-amplitude per star, a common local linear shape, and equal
    total weight per star before residual clipping. Use all wavelengths of
    the specified detector to support the boundaries of its scoring interval.
    """
    assert (a.det==det).all() and a.accepted.all()
    assert a.id.nunique()>=3 and (a.mJy>0).all()
    ids,j,count=np.unique(a.id.astype(str).to_numpy(),return_inverse=True,return_counts=True)
    loc=[np.flatnonzero(j==i) for i in range(len(ids))]
    x=a.wave.to_numpy()
    y=np.log(a.mJy.to_numpy()*x*x)
    g=np.arange(min(x.min(),INTERVAL[det][0])-.005,max(x.max(),INTERVAL[det][1])+.01,.004)
    dx=x[None,:]-g[:,None]
    base=np.exp(-.5*(dx/bandwidth)**2)/count[j]
    shape=np.full(len(g),np.median(y))
    w=np.ones(len(x))
    for _ in range(10):
        residual=y-np.interp(x,g,shape)
        offset=np.array([np.median(residual[u]) for u in loc])
        z=y-(offset-np.median(offset))[j]
        W=base*w
        W/=W.sum(axis=1,keepdims=True)
        a1=np.sum(W*dx,axis=1)
        a2=np.sum(W*dx*dx,axis=1)
        b0=np.sum(W*z,axis=1)
        b1=np.sum(W*z*dx,axis=1)
        shape=b0-(b1-a1*b0)*a1/np.maximum(a2-a1*a1,.000001)
        r=z-np.interp(x,g,shape)
        cut=max(.02,3*1.4826*np.median(np.abs(r-np.median(r))))
        w=cut/np.maximum(cut,abs(r))
    # Centre explicitly at zero median fractional difference in the test interval.
    metric=(x>=INTERVAL[det][0])&(x<=INTERVAL[det][1])
    y0=y-np.interp(x,g,shape)
    shift=np.median([np.median(y0[u[metric[u]]]) for u in loc])
    def predict(wavelength):
        xx=np.asarray(wavelength,float)
        return np.exp(np.interp(xx,g,shape)+shift)/xx**2
    return predict

def addition(w,percentile='p50'):
    r=pd.read_csv(ROOT.parent/'ring'/'spectra.csv').query("model=='grey'")
    return np.interp(w,r.micron,r['excess_mJy_'+percentile])

def score(v,det,predict):
    q=within(v,det)
    d=dict(n=len(q),median_um=q.wave.median())
    if len(q)<MINIMUM:return d
    w=q.wave.to_numpy()
    baseline=predict(w)
    flux=q.mJy.to_numpy()
    f=flux/baseline
    d.update(ratio=np.median(f),scatter=1.4826*np.median(abs(f-np.median(f))),
        reference_mJy=np.median(baseline),observed_mJy=np.median(flux),delta_mJy=np.median(flux-baseline))
    for pct in ('p16','p50','p84'):
        add=addition(w,pct)
        d['model_'+pct]=np.median(1+add/baseline)
        d['injected_'+pct]=np.median((flux+add)/baseline)
    return d

def summary(q,limit=20,bandwidth=.045):
    tests=[];values=[];curves=[]
    for det in [5,6]:
        v=pool(q,det,limit)
        assert v.id.nunique()>=4
        pred=spectrum(v,det,bandwidth)
        grid=np.linspace(*INTERVAL[det],150)
        curves.append(pd.DataFrame(dict(det=det,micron=grid,star_mJy=pred(grid),add_mJy=addition(grid))))
        target=q[(q.id==ID)&q.accepted&(q.det==det)]
        for release in ['dr1','qr3']:
            obs=target[target.release==release]
            tests.append(dict(det=det,id=ID,release=release,controls=v.id.nunique(),**score(obs,det,pred)))
            g=within(obs,det)[['key','release','det','mjd','wave','mJy']].copy()
            g['reference']=pred(g.wave)
            g['ratio']=g.mJy/g.reference
            g['with_ring']=1+addition(g.wave)/g.reference
            values.append(g)
        for star,z in v.groupby('id'):
            other=v[v.id!=star]
            med=spectrum(other,det,bandwidth)
            row=dict(det=det,id=star,release='dr1',controls=other.id.nunique(),**score(z,det,med))
            for release in ['dr1','qr3']:
                obs=target[target.release==release]
                row['target_excluding_'+release]=score(obs,det,med).get('ratio',np.nan)
            tests.append(row)
    return pd.DataFrame(tests),pd.concat(values,ignore_index=True),pd.concat(curves,ignore_index=True)

def compare(results):
    rows=[]
    for det,obs in results.groupby('det'):
        controls=obs[obs.id!=ID]
        x=controls.ratio.to_numpy()
        for r in obs[obs.id==ID].itertuples():
            if not np.isfinite(r.ratio):continue
            ro=controls['target_excluding_'+r.release]
            rows.append(dict(det=det,release=r.release,n=r.n,n_stars=len(x),
                target=r.ratio,model=r.model_p50,residual=r.ratio-r.model_p50,
                loo_min=ro.min(),loo_max=ro.max(),control_median=np.median(x),
                control_p16=np.quantile(x,.16),control_p84=np.quantile(x,.84),
                control_scatter=1.4826*np.median(abs(x-np.median(x))),
                target_high_rank=1+int((x>=r.ratio).sum()),
                no_brighter_injected=int((controls.injected_p50<=r.ratio).sum()),
                above_max_injected=int((controls.injected_p50>x.max()).sum()),
                above_p90_injected=int((controls.injected_p50>np.quantile(x,.90)).sum())))
    return pd.DataFrame(rows)

def colours(results):
    a=results[results.det==5].merge(results[results.det==6],on=['id','release'],suffixes=('_5','_6'))
    columns=['id','release','n_5','n_6']
    for k in ('ratio','model_p50','injected_p50'):
        a[k+'_colour']=a[k+'_6']/a[k+'_5']
        columns.append(k+'_colour')
    return a[columns]

def run():
    q=data()
    variants={'primary':(q,20,.045),'closest10':(q,10,.045),'closer15':(q,15,.045),
        'narrow':(q,20,.025),'broad':(q,20,.075)}
    strict=q.copy()
    strict['accepted']&=(strict.core>.97)&(strict.scatter<2)&(strict.dx.abs()<.3)&(strict.dy.abs()<.3)
    variants['strict']=(strict,20,.045)
    stats=[]
    for label,args in variants.items():
        s,v,g=summary(*args)
        if label=='primary':
            s.to_csv(ROOT/'comparison.csv',index=False,float_format='%.10g')
            v.to_csv(ROOT/'target.csv',index=False,float_format='%.10g')
            g.to_csv(ROOT/'spectrum.csv',index=False,float_format='%.10g')
            colours(s).to_csv(ROOT/'ratios.csv',index=False,float_format='%.10g')
        z=compare(s);z['version']=label
        stats.append(z)
    out=pd.concat(stats,ignore_index=True)
    out.to_csv(ROOT/'sensitivity.csv',index=False,float_format='%.10g')
    print(out[out.version=='primary'].round(4).to_string(index=False))
if __name__=='__main__':run()
