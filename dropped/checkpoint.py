"""Reproduce the 71-host Kepler checkpoint without relying on network failures."""
from acquire import ROOT, SCRATCH, fetch
from scan import reduce_files
from decisions import predict
from diagnostics import raw_checks, common
import pandas as pd
import sys


def replay():
    SCRATCH.mkdir(exist_ok=True)
    fields = pd.read_csv(ROOT.parent/'offaxis/fields.csv')
    if '--restore' in sys.argv:
        for i in fields[fields.status=='ok'].itertuples():
            r = fetch(i.kepid,i.quarter)
            if r.get('sha256')!=i.sha256:
                raise OSError(f'Cannot restore {i.kepid} Q{i.quarter}')
    c,e,s = reduce_files(fields,'checkpoint',SCRATCH)
    for name in ('coverage.csv','events.csv','injections.csv.gz'):
        file = 'checkpoint_'+name
        pd.testing.assert_frame_equal(pd.read_csv(ROOT/file),pd.read_csv(SCRATCH/file))
    e = pd.read_csv(ROOT/'checkpoint_events.csv')
    assert predict(e).to_csv(index=False,float_format='%.13g')==(ROOT/'checkpoint_forecast.csv').read_text()
    hosts = pd.read_csv(ROOT/'hosts.csv').set_index('kepid',drop=False)
    rows,details = [],[]
    for event in e.itertuples():
        info = fields[(fields.kepid==event.kepid)&(fields.quarter==event.quarter)].iloc[0]
        r, px = raw_checks(hosts.loc[event.kepid],info,event)
        r.update(common(fields,event))
        rows.append(r)
        details.extend(px)
    for table,name in [(rows,'checks'),(details,'pixels')]:
        pd.testing.assert_frame_equal(pd.DataFrame(table),pd.read_csv(ROOT/f'checkpoint_{name}.csv'),
                                      check_dtype=False)
    print('Reproduced all 420 admitted checkpoint images and their diagnostics.')


if __name__=='__main__':
    replay()
