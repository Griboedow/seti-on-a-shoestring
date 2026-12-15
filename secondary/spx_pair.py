"""Explore signed second-source amplitudes on the real SPHEREx images."""
import numpy as np
import pandas as pd
from spx_fit import stamp, common, ROOT
from stellar import target


def project(nuisance, data, noise):
    a = nuisance/noise[:,None]
    return (data-a@np.linalg.lstsq(a,data,rcond=None)[0])


def fit(r,b):
    xy, kernel, data, noise, jac, shifts = stamp(r,b)
    primary = np.array([r.a_dx,r.a_dy])
    secondary = np.array([r.dx,r.dy])
    def profile(pt):
        return common.response(xy,pt,kernel)
    records = []
    for mode,origin in [('anchor',primary),('gradients',secondary)]:
        terms = [profile(origin),np.ones(len(data)),*xy]
        if mode=='gradients':
            for h in .001*np.eye(2):
                terms.append((profile(origin+h)-profile(origin-h))/.002)
        nuisance = np.stack(terms,axis=1)
        y = project(nuisance,data/noise,noise)
        for candidate,delta in zip(['old','neighbour'],shifts[1:]):
            sky = delta@jac
            for angle in range(0,360,15):
                c,s = np.cos(np.radians(angle)),np.sin(np.radians(angle))
                move = (sky@np.array([[c,s],[-s,c]]))@np.linalg.inv(jac)
                template = profile(primary+move)*r.photosphere/noise
                z = project(nuisance,template,noise)
                information = z@z
                # The aligned template recovers itself linearly by construction.
                # Use the measured B shift instead to probe registration errors.
                alternative = profile(secondary+move)*r.photosphere/noise
                records.append(dict(key=r.key,release=r.release,det=r.det,mode=mode,position=candidate,
                                    angle=angle,value=(z@y)/information,weight=information,
                                    response=(z@alternative)/information))
    return records


def combine(d):
    rows = []
    for keys,g in d.groupby(['release','det','mode','position','angle']):
        if len(g)<7:
            continue
        w = g.weight.to_numpy()
        v = g.value.to_numpy()
        r = g.response.to_numpy()
        ratio = (w@v)/w.sum()
        leave = (w@v-w*v)/(w.sum()-w)
        rows.append(dict(zip(['release','det','mode','position','angle'],keys),n=len(g),ratio=ratio,
                    median=np.median(v),naive_se=1./np.sqrt(w.sum()),response=(w@r)/w.sum(),
                    omit_min=leave.min(),omit_max=leave.max(),effective=w.sum()**2/(w@w)))
    result = pd.DataFrame(rows)
    result.to_csv(ROOT/'pair_angles.csv',index=False,float_format='%.10g')
    stats = []
    for keys,g in result.groupby(['release','det','mode','position']):
        row = g[g.angle==0].iloc[0].to_dict()
        ref = g[g.angle!=0]
        row.update(rank=1+int((ref.ratio>=row['ratio']).sum()),others_min=ref.ratio.min(),
                   others_median=ref.ratio.median(),others_max=ref.ratio.max(),
                   contrast=row['ratio']-ref.ratio.median())
        stats.append(row)
    table = pd.DataFrame(stats)
    table.to_csv(ROOT/'pair_summary.csv',index=False,float_format='%.9g')
    print(table.round(4).to_string(index=False))


def run():
    m = pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
    p = pd.read_csv(ROOT/'spectra.csv')
    a = m[m.a_accepted & m.accepted].merge(p[['key','photosphere']],on='key',validate='one_to_one')
    b = target()
    rows = [item for r in a.itertuples() for item in fit(r,b)]
    df = pd.DataFrame(rows)
    df.to_csv(ROOT/'scratch'/'pair_detail.csv',index=False)
    combine(df)


if __name__ == '__main__':
    run()
