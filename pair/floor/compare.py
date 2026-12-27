"""Compare constrained mean/cosine changes with proper visit covariances."""
from pathlib import Path
import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent


def prep():
    d = pd.read_csv(HERE/'visits.csv.gz')
    d['parity'] = d.visit%2
    d['relative'] = d.M/d.groupby(['star','parity']).M.transform('median')
    factors = []
    for _, g in d.groupby('visit'):
        refs = g.loc[g.star!=0,'relative'].to_numpy()
        assert len(refs)>=100
        # The target contributes to no reference scale, including its own.
        mat = np.broadcast_to(refs,(len(g),len(refs))).copy()
        mat[np.flatnonzero(g.star!=0),np.arange(len(refs))]=np.nan
        factors.append(pd.Series(np.nanmedian(mat,axis=1),index=g.index))
    d['scale'] = pd.concat(factors).sort_index()
    return d


def score(y,x,vm,vx,cov,parity,signed):
    # y and x have one row per trial. A visit belongs to one of two seasons.
    fits = {}
    for q in (0,1,-1,.8):
        v = vm+q*q*vx-2*q*cov
        assert np.all(v>0)
        z = y-q*x
        parts, errors = [], []
        for p in (0,1):
            select = parity==p
            values = z[:,select]
            weight = 1/v[select]
            center = np.average(values, axis=1, weights=weight)
            delta = values-center[:,None]
            loss = (weight*delta**2).sum(axis=1)
            parts.append(loss)
            # Exact leave-one-out weighted scatter with a refitted constant.
            errors.append(weight*delta**2/(1-weight/weight.sum()))
        fits[q] = (sum(parts),np.stack(parts),np.hstack(errors))
    n = len(parity)
    gain = fits[0][0]-fits[1][0]
    by_season = fits[0][1]-fits[1][1]
    worst = (gain[:,None]-fits[0][2]+fits[1][2]).min(axis=1)/(n-3)
    if signed:
        plus, minus = fits[1], fits[-1]
        def contrast(a,b):
            return (a-b)/(a+b)
        sides = contrast(minus[1],plus[1])
        deleted = contrast(minus[0][:,None]-minus[2],plus[0][:,None]-plus[2])
        return dict(gain=contrast(minus[0],plus[0]),even=sides[0],odd=sides[1],
                    min_delete=deleted.min(axis=1),q1=plus[0]/(n-2),opposite=minus[0]/(n-2))
    return dict(q0=fits[0][0]/(n-2),q1=fits[1][0]/(n-2),
                opposite=fits[-1][0]/(n-2),q08=fits[.8][0]/(n-2),gain=gain/(n-2),
                even=by_season[0]/((parity==0).sum()-1),odd=by_season[1]/((parity==1).sum()-1),
                min_delete=worst)


def table(d,correct=True,signed=False):
    rng = np.random.default_rng(1817)
    rows = []
    for star, g in d.groupby('star'):
        scale = g.scale.to_numpy() if correct else np.ones(len(g))
        M = g.M.to_numpy()/scale
        phase = rng.uniform(0,2*np.pi)
        wave = np.median(M)*np.cos(2*np.pi*(g.mjd.to_numpy()-56735)/(365.25*2.7)+phase)
        cases = [('none',0.,0.,0.)]
        if correct and star!=0:
            for label,y,x in [('paired',1,1),('mean',1,0),('cosine',0,1),('opposed',-1,1)]:
                cases.extend((label,a,y*a,x*a) for a in [.005,.01,.02])
        y = M+np.outer([c[2] for c in cases],wave)
        out = pd.DataFrame(dict(star=star,n=len(g),case=[c[0] for c in cases],
                                added=[c[1] for c in cases]))
        for term in ('C','S'):
            X = g[term].to_numpy()/scale
            x = X + np.outer([c[3] if term=='C' else 0 for c in cases],wave)
            v = [g[col].to_numpy()/scale**2 for col in ('vM','v'+term,'cov'+term)]
            result = score(y,x,*v,g.parity.to_numpy(),signed)
            for key,vals in result.items():
                out[term+'_'+key] = vals
        rows.append(out)
    trials = pd.concat(rows,ignore_index=True)
    ref = trials[(trials.star!=0)&(trials.case=='none')].set_index('star')
    trials['peers'] = len(ref)-(trials.star!=0).astype(int)
    for k in ('C_gain','S_gain','C_q1'):
        f = ref[k]
        threshold = trials[k].to_numpy()
        lower = np.searchsorted(np.sort(f), threshold, side='left')
        # Omit the unmodified copy of the tested field star.
        lower -= (trials.star.map(f).to_numpy()<threshold).astype(int)
        trials[k+'_below'] = lower
    trials['high_scatter'] = trials.C_q1_below>.99*trials.peers
    trials['passes'] = ((trials.C_gain>0)&(trials.C_gain_below>=.99*trials.peers)&
                        (trials.S_gain_below<.99*trials.peers)&(trials.C_even>0)&
                        (trials.C_odd>0)&(trials.C_min_delete>0)&(trials.C_q1<trials.C_opposite))
    return trials


def run(signed):
    d = prep()
    prefix = "signed_" if signed else ""
    d[d.star==0].drop(columns='relative').to_csv(HERE/'target.csv',index=False,float_format='%.13g')
    for correct,key in [(False,'raw'),(True,'corrected')]:
        u = table(d,correct,signed)
        base = u[u.case=='none'].drop(columns=['case','added'])
        base.to_csv(HERE/(prefix+key+'.csv'),float_format='%.10g',index=False)
        print(key,base.iloc[0].to_dict())
        if correct:
            r = u[u.star!=0].groupby(['case','added']).agg(
                stars=('star','size'), passes=('passes','sum'), high_scatter=('high_scatter','sum'))
            r.to_csv(HERE/(prefix+'recovery.csv'))
            print(r)


if __name__=='__main__':
    run(False)
    run(True)
