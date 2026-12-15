"""Refit nested alternatives outside the GBT season, then predict the season."""
import json
import numpy as np
import pandas as pd
from rvfit import fit, SIGNALS
from core import ROOT


def main():
    df=pd.read_csv(ROOT/'rv.csv').dropna(subset=['rv','error','bjd'])
    out=df.loc[df.bjd.between(2457600,2457810),['bjd','instrument','rv','error']].copy()
    out.columns=['bjd','instrument','observed_m_s','error_m_s']
    out=out.reset_index(drop=True)
    stats={}
    for name,p in [('full',SIGNALS),('only_inner',['b','c']),('no_f',['b','c','d','h']),
                   ('only_outer',['d','f','h']),('nuisance',[])]:
        record={}
        info=fit(df,signals=p,holdout=True,validation=record)
        pred=record.pop('predicted')
        out['pred_'+name+'_m_s']=pred
        err=pred-out.observed_m_s.to_numpy()
        if name=='full':
            for k,v in record.items():out[k+'_m_s']=v
            frozen=json.loads((ROOT/'fit.json').read_text())['holdout']
            diff=max(abs(v-frozen['values'][k]) for k,v in info['values'].items())
            print('Maximum parameter discrepancy from the frozen fit',diff)
            assert diff<1e-2
        stats[name]=dict(n_train=info['n'],n_test=len(out),rms_m_s=float(np.sqrt(np.mean(err**2))),
                         mean_m_s=float(np.mean(err)),median_abs_m_s=float(np.median(abs(err))))
    # Resample entire 10-day epochs, keeping all competing forecasts paired.
    grp=np.floor((out.bjd.to_numpy()-2450000)/10)
    dates,g=np.unique(grp,return_inverse=True)
    rng=np.random.default_rng(20261215)
    index=rng.integers(0,len(dates),size=(10000,len(dates)))
    def eval_blocks(name):
        ss=np.bincount(g,weights=(out['pred_'+name+'_m_s']-out.observed_m_s)**2)
        return np.sqrt(np.sum(ss[index],axis=1)/np.sum(np.bincount(g)[index],axis=1))
    for k in stats:
        v=eval_blocks(k)-eval_blocks('full')
        stats[k]['n_blocks']=len(dates)
        stats[k]['rms_minus_full_95pct_block_bootstrap_m_s']=np.quantile(v,[.025,.975]).tolist()
        print(k,stats[k])
    out.to_csv(ROOT/'holdout.csv',index=False,float_format='%.14g')
    (ROOT/'holdout.json').write_text(json.dumps(stats,indent=2,allow_nan=False)+'\n')


if __name__=='__main__':
    main()
