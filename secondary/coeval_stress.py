"""Explore how field calibration and incomplete W2 apertures affect correlations."""
import numpy as np
import pandas as pd
from scipy.stats import rankdata
from coeval import corr, detrend, estimate, visits, ROOT, A, B


def frame(name):
    return pd.read_csv(ROOT/('coeval_'+name+'.csv'),dtype={'Source':str,'scan_id':str})


def inputs(scans):
    cat = frame('sources')
    cat = cat[cat.clean].copy()
    cat['w3signed'] = cat.w3flux/cat.w3sigflux
    names = np.sort(cat.Source.unique())
    def array(d,key,band=None):
        q = d if band is None else d[d.band==band].merge(cat[['Source','scan_id']],on=['Source','scan_id'])
        return q.pivot(index='Source',columns='scan_id',values=key).reindex(index=names,columns=scans)
    mag = array(cat,'w2mpro').median(axis=1)
    snr = array(cat,'w3signed').median(axis=1)
    images = frame('images')
    apertures = frame('apertures')
    masked = array(apertures,'nearest_mask',2)
    methods = {
        'catalogue':(array(cat,'flux2'),array(cat,'flux3')),
        'two':(array(images,'star',2),array(images,'star',3)),
        'single':(array(images,'single',2),array(images,'single',3)),
        'mixed':(array(cat,'flux2'),array(images,'star',3))
    }
    for band in [2,3]:
        assert apertures[apertures.band==band].magzp.nunique()==1
    for radius in [2,3,4]:
        raw3 = array(apertures,'r'+str(radius),3)
        methods['catalogue_ap'+str(radius)] = (array(cat,'flux2'),raw3)
        methods['ap2_ap'+str(radius)] = (array(apertures,'r2',2),raw3)
    return methods,mag,snr,masked


def corr_rows(x,y):
    x = x-x.mean(axis=1,keepdims=True)
    y = y-y.mean(axis=1,keepdims=True)
    return (x*y).sum(axis=1)/np.sqrt((x*x).sum(axis=1)*(y*y).sum(axis=1))


def bootstrap(x,y,refs,mask,seed):
    rng = np.random.default_rng(seed)
    keep = refs & ~refs.index.isin([A,B])
    matrices = []
    for z in [x,y]:
        valid = keep & (z.notna().sum(axis=1)>=3) & (z.median(axis=1)>0)
        v = z.to_numpy()[keep]
        v[~valid[keep].to_numpy()] = np.nan
        scale = np.full(len(v),np.nan)
        good = valid[keep].to_numpy()
        scale[good] = np.nanmedian(v[good],axis=1)
        matrices.append(v[:,mask]/scale[:,None])
    rows = []
    for _ in range(20):
        index = rng.integers(0,keep.sum(),size=(100,keep.sum()))
        a = x.loc[B].to_numpy()[mask]/np.nanmedian(matrices[0][index],axis=1)
        b = y.loc[B].to_numpy()[mask]/np.nanmedian(matrices[1][index],axis=1)
        rows.append(corr_rows(a,b))
    u = np.concatenate(rows)
    return dict(bootstrap_n=int(np.isfinite(u).sum()),p05=np.nanquantile(u,.05),
                p50=np.nanmedian(u),p95=np.nanquantile(u,.95))


def run():
    v = visits()
    t = v.mjd.to_numpy()
    methods,mag,snr,masked = inputs(v.scan_id)
    rows = []
    for method,(x,y) in methods.items():
        versions = ['uncalibrated','standard']
        if method in ['two','single']:
            versions += ['bright','similar','frequent','clean_core','complete_aperture']
        elif method in ['catalogue','mixed','catalogue_ap3']:
            versions += ['clean_core']
        for variant in versions:
            refs = mag.between(7.7,11.5)
            if variant=='bright':
                refs = mag.between(7.7,10.7)
            if variant=='similar':
                refs = (mag-mag[B]).abs()<=1
            if variant=='frequent':
                refs &= ((x+y).notna().sum(axis=1)>=6)
            def correct(z,omit):
                if variant=='uncalibrated':
                    return np.ones(len(t))
                return estimate(z[refs],omit)[0]
            mx = x.copy()
            if variant=='clean_core':
                mx = x.where(masked>=2)
            elif variant=='complete_aperture':
                mx = x.where(methods['ap2_ap3'][0].notna())
            mask = (mx+y).loc[B].notna().to_numpy()
            bx = mx.loc[B].to_numpy()/correct(x,[A,B])
            by = y.loc[B].to_numpy()/correct(y,[A,B])
            xx,yy = bx[mask],by[mask]
            omit = [corr(np.delete(xx,i),np.delete(yy,i)) for i in range(len(xx))]
            row = dict(method=method,variant=variant,n=int(mask.sum()),r=corr(xx,yy),
                       spearman=corr(rankdata(xx),rankdata(yy)),omit_min=min(omit),omit_max=max(omit),
                       trend_removed=corr(detrend(xx,t[mask]),detrend(yy,t[mask])))
            # Keep the original calibrator pool when cutting central defects
            # in B and its paired control. Only the tested epochs change.
            if variant=='standard':
                row.update(bootstrap(x,y,refs,mask,seed=61017))
            pairs = []
            for name in mag.index:
                if name in [A,B] or abs(mag[name]-mag[B])>1.:
                    continue
                valid = mask & (mx+y).loc[name].notna().to_numpy()
                if valid.sum()<6:
                    continue
                cx,cy = correct(x,[A,B,name]),correct(y,[A,B,name])
                def score(k):
                    return corr((mx.loc[k].to_numpy()/cx)[valid],(y.loc[k].to_numpy()/cy)[valid])
                pairs.append((score(name)>=score(B),.5*snr[B]<=snr[name]<=2.*snr[B]))
            row.update(pairs=len(pairs),higher=sum(p for p,q in pairs),
                       matched=sum(q for p,q in pairs),matched_higher=sum(p and q for p,q in pairs))
            rows.append(row)
    out = pd.DataFrame(rows)
    out.to_csv(ROOT/'coeval_stress.csv',index=False,float_format='%.9g')
    print(out.round(3).to_string(index=False))


if __name__ == '__main__':
    run()
