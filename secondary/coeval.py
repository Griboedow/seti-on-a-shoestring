"""Compare simultaneous WISE flux correlations on matched frame subsets."""
import numpy as np
import pandas as pd
from coeval_data import ROOT, OLD, A, B, visits


def corr(x,y):
    a,b = x-x.mean(),y-y.mean()
    return (a@b)/np.sqrt((a@a)*(b@b))


def detrend(x,t):
    return x - np.polyval(np.polyfit(t-t.mean(),x,1),t-t.mean())


def measure(data):
    rows = []
    for r in data.itertuples():
        rows.append((r.Source,r.scan_id,r.flux2,r.flux3,r.w2mpro))
    return pd.DataFrame(rows,columns=['id','scan','cat2','cat3','mag2'])


def estimate(a, omit):
    clean = a[~a.index.isin(omit)].copy()
    clean = clean[(clean.notna().sum(axis=1)>=3)&(clean.median(axis=1)>0)]
    x = clean.to_numpy()
    z = np.nanmedian(x/np.nanmedian(x,axis=1)[:,None],axis=0)
    if not (np.isfinite(z).all() and (z>0).all()):
        raise ValueError('Insufficient positive reference stars')
    return z, np.isfinite(x).sum(axis=0)


def run():
    v = visits()
    t = v.mjd.to_numpy()
    raw = pd.read_csv(ROOT/'coeval_sources.csv',dtype={'Source':str,'scan_id':str})
    r = measure(raw[raw.clean])
    assert not r.duplicated(['id','scan']).any()
    index = np.sort(r.id.unique())
    def array(d,key):
        return d.pivot(index='id',columns='scan',values=key).reindex(index=index,columns=v.scan_id)
    w2 = array(r,'cat2')
    w3 = array(r,'cat3')
    mag = array(r,'mag2').median(axis=1)
    variants = {'catalogue':(w2,w3), 'catalogue_over_A':(w2/w2.loc[A],w3/w3.loc[A])}
    if (ROOT/'coeval_images.csv').exists():
        f = pd.read_csv(ROOT/'coeval_images.csv',dtype={'Source':str}).rename(columns={'Source':'id','scan_id':'scan'})
        images = []
        for det in [2,3]:
            q = f[f.band==det].merge(r[['id','scan']],on=['id','scan'],validate='one_to_one')
            images.append({k:array(q,k) for k in ['star','near','single']})
        u,z = images
        variants.update(image_over_A=(u['star'],z['star']),mixed=(w2,z['star']),
                        single_over_A=(u['single'],z['single']))
    scores, field, target, total = [], [], [], []
    for method, (x,y) in variants.items():
        for calibrated in [False,True]:
            def correct(u, omit):
                refs = u[mag.between(7.7,11.5)]
                z,n = estimate(refs,omit)
                return (z if calibrated else np.ones(len(z))),n
            x0,y0 = x.loc[B].to_numpy(),y.loc[B].to_numpy()
            keep = np.isfinite(x0+y0)
            assert keep.all()
            label = dict(method=method,field_corrected=calibrated)
            sx,nx = correct(x,[A,B])
            sy,ny = correct(y,[A,B])
            bx,by = x0/sx,y0/sy
            r0 = corr(bx,by)
            leave = [corr(np.delete(bx,i),np.delete(by,i)) for i in range(len(t))]
            raw_stats = dict(r=r0,trend_removed=corr(detrend(bx,t),detrend(by,t)),omit_min=min(leave),
                    omit_max=max(leave),w2_std=bx.std()/bx.mean(),w3_std=by.std()/by.mean(),
                    w2_slope_on_w3=np.polyfit(by/by.mean(),bx/bx.mean(),1)[0])
            for i,scan in enumerate(v.scan_id):
                target.append(dict(**label,scan=scan,mjd=t[i],rel2=bx[i]/bx.mean(),rel3=by[i]/by.mean(),
                             field2=sx[i],field3=sy[i],nref2=int(nx[i]),nref3=int(ny[i]),omit_r=leave[i]))
            results = []
            for star in index:
                diff = mag[star]-mag[B]
                if star in (A,B) or abs(diff)>1.:
                    continue
                xx,yy = x.loc[star].to_numpy(),y.loc[star].to_numpy()
                mask = np.isfinite(xx+yy)
                if mask.sum()<6:
                    continue
                xcorr,_ = correct(x,[A,B,star])
                ycorr,_ = correct(y,[A,B,star])
                xx,yy,xp,yp = (v[mask] for v in (xx/xcorr,yy/ycorr,x0/xcorr,y0/ycorr))
                tm = t[mask]
                rec = dict(**label,Source=star,n=int(mask.sum()),delta_w2=diff,
                    epochs=' '.join(v.scan_id[mask].to_list()),r=corr(xx,yy),paired_B=corr(xp,yp),
                    trend_removed=corr(detrend(xx,tm),detrend(yy,tm)),
                    trend_removed_B=corr(detrend(xp,tm),detrend(yp,tm)),
                    field2_B3=corr(xx,yp),B2_field3=corr(xp,yy),std2=xx.std()/xx.mean(),
                    std3=yy.std()/yy.mean())
                results.append(rec)
            controls = pd.DataFrame(results)
            scores.extend(results)
            for width, nmin in [(1.,6),(.5,6),(1.,8)]:
                c = controls[(controls.delta_w2.abs()<=width)&(controls.n>=nmin)]
                total.append(dict(**label,**raw_stats,width=width,min_visits=nmin,n=len(c),
                    higher=int((c.r>=c.paired_B).sum()),higher_full=int((c.r>=r0).sum()),
                    median_c=c.r.median(),median_B=c.paired_B.median(),
                    detrended_higher=int((c.trend_removed>=c.trend_removed_B).sum()),
                    field2_B3_higher=int((c.field2_B3>=c.paired_B).sum()),
                    B2_field3_higher=int((c.B2_field3>=c.paired_B).sum()),
                    median_std2=c.std2.median(),median_std3=c.std3.median()))
    table = pd.DataFrame(total)
    for name,q in [('coeval_controls',pd.DataFrame(scores)),('coeval_target',pd.DataFrame(target)),
                   ('coeval_summary',table)]:
        q.to_csv(ROOT/(name+'.csv'),index=False,float_format='%.9g')
    print(table[(table.width==1)&(table.min_visits==6)].round(4).to_string(index=False))


if __name__ == '__main__':
    run()
