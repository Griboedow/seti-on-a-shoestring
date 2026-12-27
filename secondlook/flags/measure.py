"""Eclipse enrichment against the fixed, independent TESS clocks."""
from pathlib import Path
import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
GRID = 8192
NNULL = 4095
NSIM = 512
SEED = 20261227
DEPTHS = np.array([0.,.05,.10,.20,.40])
BANDS = ('both','g','r')
CLASSES = ('clean','bit15','other')


def load():
    a = np.load(ROOT/'epochs.npz')
    meta = pd.read_csv(ROOT/'objects.csv')
    d = meta.iloc[a['oid']][['tic','band']].reset_index(drop=True)
    d['band'] = d.band.str[1]
    d['btjd'] = a['btjd']
    d['flux'] = a['flux'].astype(float)
    d['kind'] = np.select([a['flags']==0,a['flags']==32768],CLASSES[:2],default='other')
    return d


def window(phase,flux,center,h):
    """Count central and control detections and dips by cumulative sums."""
    ix = np.argsort(phase)
    phi = phase[ix]
    phi = np.concatenate((phi-1,phi,phi+1))
    self_flux = np.tile(flux[ix],3)
    def limits(pos):
        return np.searchsorted(phi,pos-h),np.searchsorted(phi,pos+h,side='right')
    a,b = limits(center)
    c,e = limits(center-.25)
    f,g = limits(center+.25)
    def cumulative(depth=0.):
        return np.r_[0,np.cumsum(self_flux*(1-depth)<=.9)]
    z = cumulative()
    counts = dict(core=b-a,dips=z[b]-z[a],side=e-c+g-f,side_dips=z[e]-z[c]+z[g]-z[f])
    nc,ns = counts['core'],counts['side']
    def rate(x,n):
        return np.divide(x,n,out=np.full(len(n),np.nan),where=n>0)
    ctrl = rate(counts['side_dips'],ns)
    diff = rate(counts['dips'],nc)-ctrl
    def add(indices,depth):
        u = cumulative(depth)
        return rate(u[b[indices]]-u[a[indices]],nc[indices])-ctrl[indices]
    return counts,diff,add


def wrap(phi):
    return abs((phi+.5)%1-.5)


def contrast(r,d,secondary=False,rng=None):
    phase = ((d.btjd.values-r.btjd)/r.period)%1
    far = (wrap(phase)>r.width/r.period)&(wrap(phase-r.phase)>r.width2/r.period)
    center = r.phase if secondary else 0.
    h = (r.width2 if secondary else r.width)/r.period/4
    x = (phase-center)%1
    shifts = np.arange(GRID if rng is not None else 1)/GRID
    ans = dict(tic=r.tic,kind=d.kind.iloc[0],eclipse='secondary' if secondary else 'primary',
               total=len(d),far=far.sum(),far_dips=np.sum(far&(d.flux.values<=.9)))
    perm,inject = [],[]
    for name in BANDS:
        m = np.ones(len(d),dtype=bool) if name=='both' else d.band.values==name
        counts,diff,add = window(x[m],d.flux.values[m],shifts,h)
        ans['delta_'+name] = diff[0]
        if name=='both':
            ans.update({k:v[0] for k,v in counts.items()})
            if rng is not None and np.isfinite(diff[0]):
                allowed = np.flatnonzero(np.isfinite(diff))
                choices = rng.choice(allowed,size=NNULL+NSIM,replace=True)
        if rng is not None and np.isfinite(ans['delta_both']):
            perm.append(diff[choices[:NNULL]])
            inject.append(np.array([add(choices[NNULL:],f) for f in DEPTHS]))
    return ans,np.array(perm),np.array(inject)


def score(d):
    rows = []
    rng = np.random.default_rng(SEED)
    null,sim = [],[]
    stars = pd.read_csv(ROOT/'sample.csv').set_index('tic',drop=False)
    for (tic,kind),g in d.groupby(['tic','kind'],sort=True):
        r = stars.loc[tic]
        for secondary in [False,True]:
            target = kind=='bit15' and not secondary
            row,p,a = contrast(r,g,secondary,rng if target else None)
            rows.append(row)
            if p.size:
                null.append(p)
                sim.append(a)
    results = pd.DataFrame(rows)
    summary = []
    for (kind,eclipse),t in results.groupby(['kind','eclipse']):
        z = t.dropna(subset=['delta_both'])
        out = dict(kind=kind,eclipse=eclipse,targets=len(t),supported=len(z),
                   measurements=t.total.sum(),far=t.far.sum(),far_dips=t.far_dips.sum(),
                   core=z.core.sum(),dips=z.dips.sum(),side=z.side.sum(),side_dips=z.side_dips.sum())
        for band in BANDS:
            x = z['delta_'+band]
            out['n_'+band] = x.count()
            out['mean_'+band] = x.mean()
        summary.append(out)
    return results,pd.DataFrame(summary),np.asarray(null),np.asarray(sim)


def decision(results,null,sim):
    z = results[(results.kind=='bit15')&(results.eclipse=='primary')].dropna(subset=['delta_both'])
    obs = z[['delta_'+b for b in BANDS]].values
    val,green,red = np.nanmean(obs,axis=0)
    n = len(z)
    assert n==len(null)==len(sim)
    reference = null[:,0,:].mean(axis=0)
    cutoff = np.quantile(reference,.99)
    rank = (1+np.sum(reference>=val-1.e-12))/(1+NNULL)
    min_delete = (obs[:,0].sum()-obs[:,0].max())/(n-1)
    passed = n>=15 and min(green,red,min_delete)>0 and rank<=.01
    rule = dict(n=n,mean=val,g=green,r=red,delete_min=min_delete,
                shifts=NNULL,q99=cutoff,rank=rank,passed=bool(passed))
    means = np.nanmean(sim,axis=0)
    delete = (sim[:,0].sum(axis=0)-sim[:,0].max(axis=0))/(n-1)
    ok = (means[0]>cutoff)&(means[1]>0)&(means[2]>0)&(delete>0)&(n>=15)
    power = pd.DataFrame(dict(loss=DEPTHS,trials=NSIM,passes=ok.sum(axis=1),
                              rate=ok.mean(axis=1)))
    return rule,power,reference


def main():
    results,summary,null,sim = score(load())
    rule,power,_ = decision(results,null,sim)
    print(summary.round(4).to_string(index=False))
    print(rule)
    print(power.to_string(index=False))
    for k,data in [('stars',results),('summary',summary),('decision',pd.DataFrame([rule])),
                   ('recovery',power)]:
        data.to_csv(ROOT/(k+'.csv'),index=False,float_format='%.11g')


if __name__=='__main__':
    main()
