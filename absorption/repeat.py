"""Out-of-sample test of the exploratory Na–CO associations."""
import numpy as np
import pandas as pd
import requests
from scipy.stats import spearmanr
from sampling import ROOT,raw,fid,convolve,d3_metadata
from mearth import eligible,plan,spectrum,indices,manifest
from structure import project
from carbon import lines,erase,strongest


def selection():
    q = eligible().iloc[41:].copy()
    used = pd.read_csv(ROOT/'matches.csv').newton_Name.dropna()
    t = q[~q.Name.isin(used)].head(40)
    locked = pd.read_csv(ROOT/'repeat_plan.csv')
    assert t.short.tolist()==locked.short.tolist()
    for label in ['ks','rv','EWNa']:
        assert np.allclose(t[label].astype(float),locked[label])
    return t


def series(s,x):
    w = s['wave']
    use = (w>=2.27)&(w<=2.40)&(s['snr']>4)
    ok = (w>=2.26)&(w<=2.41)&(s['snr']>4)
    if w[ok].min()>=x.min() or w[ok].max()<=x.max():
        raise ValueError('incomplete K band')
    if use.sum()*np.median(np.diff(w[use]))<.9*(2.40-2.27):
        raise ValueError('less than 90 percent usable')
    val = np.log(np.interp(x,w[ok],s['fnu'][ok])*x*x)
    return val-np.median(val)


def run():
    heldout = selection()
    x = np.arange(2.27,2.401,.00050)
    original = plan().iloc[1:]
    ref = np.median([series(spectrum(r)[0],x) for r in original.itertuples()],axis=0)
    core = raw(fid('ACES'))
    points = pd.DataFrame(dict(wave=x,bandwidth=x/2000))
    k = strongest(lines(),2)
    repl = erase(core,k.wave.to_numpy(),12,0)[0]
    template = np.log(convolve(core,points)[0]/convolve(repl,points)[0])
    bands = d3_metadata()
    rows = []
    manifest.clear()
    for r in heldout.itertuples():
        row = dict(name=r.short,ks=r.ks,Na_A=float(r.EWNa),rv=r.rv,used=False)
        try:
            if not np.isfinite(r.rv):
                raise ValueError('missing RV')
            s,h = spectrum(r)
            row.update(h)
            response = series(s,x)-ref
            row['coefficient'],row['corr'] = project(x,response,template,2)
            z = indices(s,bands)
            row.update(head=z['head'],d3=z['d3_dr1'],used=True)
        except requests.RequestException:
            row.update(reason='file unavailable')
        except AssertionError:
            row.update(reason='header, pointing, date or coverage')
        except ValueError as e:
            row.update(reason=str(e))
        rows.append(row)
        print(r.short,row['used'],flush=True)
    pd.DataFrame(manifest).to_csv(ROOT/'repeat_sources.csv',index=False)
    df = pd.DataFrame(rows)
    df.to_csv(ROOT/'repeat_stars.csv',index=False,float_format='%.9g')
    facts = pd.read_csv(ROOT/'sodium.csv').query("subset=='all' and proxy=='Na_A'")
    calibration = pd.read_csv(ROOT/'structure_stars.csv').iloc[1:]
    summary = []
    for r in facts.itertuples():
        z = df[df.used&df[r.metric].notna()]
        obs = z[r.metric].to_numpy()
        pred = z.Na_A.to_numpy()*r.slope+r.intercept
        base = calibration[r.metric].median()
        rms = np.sqrt(np.mean((obs-pred)**2))
        flat = np.sqrt(np.mean((obs-base)**2))
        summary.append(dict(metric=r.metric,n=len(z),spearman=spearmanr(z.Na_A,obs).statistic,
                            prediction_rmse=rms,constant_rmse=flat,ratio=rms/flat,base=base,
                            min_Na_A=z.Na_A.min(),max_Na_A=z.Na_A.max()))
    results = pd.DataFrame(summary)
    results.to_csv(ROOT/'repeat_test.csv',index=False,float_format='%.9g')
    print(results.round(6).to_string(index=False))


if __name__=='__main__':
    run()
