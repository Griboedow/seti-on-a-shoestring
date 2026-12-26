"""Combine frozen TESS cohorts without counting the engineering pair twice."""
from pathlib import Path
import pandas as pd
import numpy as np
from acquire import ROOT
from decisions import check,predict


def load():
    pieces = sorted(ROOT.glob('batch*_forecast.csv'))
    tables = {'coverage':[],'trials':[],'events':[],'paired':[],'files':[]}
    record = []
    for path in pieces:
        name = path.name.split('_')[0]
        available = []
        first = pd.read_csv(path)
        for stage in ['early','late']:
            label = str(ROOT/f'{name}_{stage}_')
            if not Path(label+'coverage.csv').exists():
                continue
            available.append(stage)
            read = lambda k: pd.read_csv(label+k+'.csv'+('.gz' if k=='trials' else ''))
            f,c,e,r = [read(k) for k in ['files','coverage','events','trials']]
            assert set(c.tic)==set(f[f.status=='ok'].tic)
            ok = c[c.status=='ok']
            assert (ok.n==6*ok.groups).all() and (ok.aligned<=ok.complete).all()
            assert len(e)==ok.dip_loss.sum()+ok.peak_loss.sum()
            assert len(r)==len(ok)*256*12
            for key,table in zip(['files','coverage','events','trials'],[f,c,e,r]):
                tables[key].append(table.assign(batch=name,stage=stage))
            record.append(dict(batch=name,stage=stage,requested=len(f),acquired=len(c),usable=len(ok),
                               samples=int(ok.n.sum()),events=len(e),passed=int(e.survives.sum()),
                               forecasts=len(first) if stage=='early' else 0))
            if stage=='early':
                assert predict(e).to_csv(index=False,float_format='%.12g')==path.read_text()
                previous = set(f.tic)
            else:
                assert set(f.tic)<=previous
                pd.testing.assert_frame_equal(check(first,e),pd.read_csv(ROOT/f'{name}_validation.csv'),
                                              check_dtype=False)
        if 'late' in available:
            tables['paired'].append(pd.read_csv(ROOT/f'{name}_paired.csv').assign(batch=name))
    data = {k:pd.concat(v,ignore_index=True) for k,v in tables.items()}
    for key in ['files','coverage']:
        assert not data[key].duplicated(['stage','tic']).any()
    return data,pd.DataFrame(record)


def report():
    data,cohorts = load()
    print(cohorts.to_string(index=False))
    cohorts.to_csv(ROOT/'cohorts.csv',index=False)
    c = data['coverage'].query('status=="ok"').copy()
    c['isolated'] = c.groupby(['batch','stage','sector']).tic.transform('size')==1
    c['unreachable'] = c.sd*8>.15
    c['crowded'] = c.crowd<.5
    totals = c.groupby(['stage','group']).agg(
        stars=('tic','size'),solo=('isolated','sum'),crowded=('crowded','sum'),
        noisy=('unreachable','sum'),complete=('complete','sum'),aligned=('aligned','sum'),
        groups=('groups','sum'),samples=('n','sum'),raw_dips=('dip_6','sum'),
        optical_dips=('dip_optical','sum'),lost_dips=('dip_loss','sum'),dips=('dip_event','sum'),
        raw_peaks=('peak_6','sum'),optical_peaks=('peak_optical','sum'),lost_peaks=('peak_loss','sum'),
        peaks=('peak_event','sum')).astype(int)
    totals.to_csv(ROOT/'survey.csv')
    print(totals.to_string())
    d = data['trials']
    keys = ['group','tic','level','through','trial']
    a = d[d.stage=='early'].merge(d[d.stage=='late'],on=keys,suffixes=('_a','_b'),validate='one_to_one')
    a = a[(a.crowd_a>=.5)&(a.crowd_b>=.5)].copy()
    a['ok'] = (a.ok_a==1)&(a.ok_b==1)&a.depth_b.between(.75*a.depth_a,1.25*a.depth_a)
    paired = a.groupby(['tic','level','through']).agg(trials=('ok','size'),detected=('ok','sum'))
    saved = data['paired'].set_index(['tic','level','through']).sort_index()
    pd.testing.assert_frame_equal(paired,saved[['trials','detected']],check_dtype=False)
    individual = d.groupby(['stage','group','level','through']).agg(
        hosts=('tic','nunique'),trials=('ok','size'),hits=('ok','sum'))
    joint = a.assign(stage='paired').groupby(['stage','group','level','through']).agg(
        hosts=('tic','nunique'),trials=('ok','size'),hits=('ok','sum'))
    table = pd.concat([individual,joint]).astype(int)
    table.to_csv(ROOT/'efficiency.csv')
    print(table.query('through==0').to_string())
    print('Common usable visits',len(set(c[c.stage=='early'].tic)&set(c[c.stage=='late'].tic)))


if __name__=='__main__':
    report()
