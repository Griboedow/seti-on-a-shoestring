"""Score the original three checkpoints with the full multiplicity penalty."""
import sys
import pandas as pd

from acquire import ROOT, SCRATCH, fetch
from scan import reduce_files
from decisions import later_score


def run(restore):
    forecasts = pd.read_csv(ROOT/'checkpoint_forecast.csv')
    files = pd.read_csv(ROOT/'priority_files.csv')
    period = pd.read_csv(ROOT/'hosts.csv').set_index('kepid').koi_period
    assert set(files.kepid)==set(forecasts.kepid)
    assert files.quarter.between(10,17).all()
    if restore:
        SCRATCH.mkdir(exist_ok=True)
        for f in files[files.status=='ok'].itertuples():
            assert fetch(f.kepid,f.quarter)['sha256']==f.sha256
    coverage, data, _ = reduce_files(files,'priority')
    hits = data[(data.match==1)&(data.test=='outside')]
    checks = []
    for r in forecasts.itertuples():
        b = hits[(hits.kepid==r.kepid)&(hits.channel!=r.channel)]
        c = coverage[(coverage.kepid==r.kepid)&(coverage.channel!=r.channel)]
        stat, rank = later_score(r.phase,period[r.kepid],b)
        checks.append(dict(kepid=r.kepid,phase=r.phase,usable=int(c.outside_n.sum()),
                           hits=len(b),second=stat,rank=rank,adjusted=min(1.,rank*10),
                           needs_raw=stat>0 and rank*10<=.025))
    result = pd.DataFrame(checks)
    result.to_csv(ROOT/'priority_validation.csv',index=False,float_format='%.13g')
    print(result.to_string(index=False))


if __name__=='__main__':
    run('--restore' in sys.argv)
