"""Partial early run and exact archive replay for the charge survey."""
import sys
import pandas as pd

from acquire import ROOT,SCRATCH,fetch
from scan import reduce_files
from decisions import predict


def restore(files):
    SCRATCH.mkdir(exist_ok=True)
    for r in files[files.status=='ok'].itertuples():
        if fetch(r.kepid,r.quarter).get('sha256')!=r.sha256:
            raise OSError(f'Cannot verify KIC {r.kepid} Q{r.quarter}')


def run(restore_files=False):
    catalog = pd.read_csv(ROOT.parent/'nightside/inputs.csv')
    initial = catalog[~catalog.kepid.isin(pd.read_csv(ROOT.parent/'offaxis/fields.csv').kepid)]
    if restore_files:
        restore(initial)
    coverage,events,injections = reduce_files(initial,'second')
    new = pd.read_csv(ROOT/'second_events.csv')
    early = pd.concat([pd.read_csv(ROOT/'checkpoint_events.csv'),new],ignore_index=True)
    chosen = predict(early)
    chosen.to_csv(ROOT/'second_forecast.csv',index=False,float_format='%.13g')
    print(chosen)


if __name__=='__main__':
    if '--full' in sys.argv:
        for stage in ['early','late']:
            restore(pd.read_csv(ROOT/f'{stage}_files.csv'))
    else:
        run('--restore' in sys.argv)
