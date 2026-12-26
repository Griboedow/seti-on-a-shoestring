"""Fit the planned synchronous stellar substitution without changing the controls."""
import numpy as np
import pandas as pd
from physics import ROOT
from extract import metadata,window
from score import evaluate,compare


def analyze(later,files,catalog,raw,keys):
    stage = 'late' if later else 'early'
    settings = [(f's{d}',v) for d in [0,-45,45,-90,90] for v in [100,500,2000]]
    qdata = pd.read_csv(ROOT/f'{stage}_quarters.csv')
    orbits = pd.read_csv(ROOT/f'{stage}_orbits.csv.gz')
    allrows,totals = [],[]
    for i,r in enumerate(catalog[catalog.kepid.isin(keys)].itertuples()):
        quarters = qdata[qdata.kepid==r.kepid].quarter
        active = files[(files.kepid==r.kepid)&files.quarter.isin(quarters)]
        others = raw[(raw.kepid==r.kepid)&(raw.koi_disposition!='FALSE POSITIVE')]
        rows = []
        for f in active.itertuples():
            _,obs = window(f,r,others,details=True)
            rows.extend(obs)
        df = pd.DataFrame(rows)
        old = orbits[(orbits.kepid==r.kepid)&orbits.quarter.isin(quarters)]
        np.testing.assert_allclose(df[old.columns],old,atol=1e-7)
        allrows.append(df)
        score,_ = evaluate(r.kepid,df,r.bound,True,settings=settings)
        totals.append(score)
        if i%10==0:
            print(stage,i+1,flush=True)
    result = pd.concat(totals,ignore_index=True).merge(catalog[['kepler_name','kepid','stress','bound']])
    return result,pd.concat(allrows,ignore_index=True)


def run():
    files,catalog,raw = metadata()
    keys = pd.read_csv(ROOT/'pairs.csv').kepid
    e,ea = analyze(False,files,catalog,raw,keys)
    l,la = analyze(True,files,catalog,raw,keys)
    obs = pd.concat([ea,la])
    assert len(obs)==8428
    s = obs.groupby('kepid').agg(samples=('n','sum'),cycles=('n','size'),ceiling=('limit','max'),
        maximum=('maximum','max'),raw=('raw','sum'),partial=('partial','sum'),noise=('noise','median'))
    s['norm'] = np.sqrt(s.raw)
    s['projected'] = np.sqrt(s.partial)
    s['needed'] = 2500./s.projected
    s.to_csv(ROOT/'information.csv',float_format='%.12g')
    truth = pd.read_csv(ROOT/'trials.csv.gz').query('model=="exact"')
    joint = compare(e,l).merge(truth[['kepid','level','both']].rename(columns={'both':'planet'}),
                               on=['kepid','level'],validate='many_to_one')
    joint['overlap'] = joint.both&joint.planet
    joint.to_csv(ROOT/'substitution.csv.gz',index=False,float_format='%.12g',
                 compression={'method':'gzip','mtime':0})
    counts = joint.groupby(['model','level']).agg(hosts=('kepid','size'),planet=('planet','sum'),
                         star=('both','sum'),common=('overlap','sum'))
    counts.to_csv(ROOT/'impostors.csv')
    print(counts.to_string())
    print(s[['norm','projected','needed']].describe())


if __name__=='__main__':
    run()
