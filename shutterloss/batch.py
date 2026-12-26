"""Run a frozen cohort without overwriting full-survey or other cohort products."""
import sys
import pandas as pd

from acquire import ROOT,SCRATCH,files
from contrast import run
from decisions import predict,check,sensitivity


def main(name,late,restore):
    stage = name+'_early'
    now = name+'_late' if late else stage
    inputs = pd.read_csv(ROOT/f'{now}_files.csv')
    if restore:
        SCRATCH.mkdir(exist_ok=True)
        for t in inputs[inputs.status=='ok'].itertuples():
            r = files((t.tic,t.sector))
            for key in ['slow_hash','fast_hash']:
                if getattr(t,key)!=r.get(key):
                    raise OSError(f'Cannot restore TIC {t.tic} in sector {t.sector}')
    p = ROOT/f'{name}_forecast.csv'
    if late:
        forecast = predict(pd.read_csv(ROOT/f'{stage}_events.csv'))
        assert p.read_text()==forecast.to_csv(index=False,float_format='%.12g')
    run(now)
    events = pd.read_csv(ROOT/f'{now}_events.csv')
    trials = pd.read_csv(ROOT/f'{now}_trials.csv.gz')
    keys = ['tic','level','through']
    out = trials.groupby(keys).agg(trials=('ok','size'),detected=('ok','sum'))
    out.to_csv(ROOT/f'{now}_recovery.csv')
    if not late:
        preds = predict(events)
        p.write_text(preds.to_csv(index=False,float_format='%.12g'))
        print(preds)
        return
    results = check(forecast,events)
    results.to_csv(ROOT/f'{name}_validation.csv',index=False)
    initial = pd.read_csv(ROOT/f'{stage}_trials.csv.gz')
    pair = initial.merge(trials,on=keys+['trial'],suffixes=('_early','_late'))
    pair = pair[(pair.crowd_early>=.5)&(pair.crowd_late>=.5)]
    pair['hit'] = ((pair.ok_early==1)&(pair.ok_late==1)&
                   pair.depth_late.between(.75*pair.depth_early,1.25*pair.depth_early)).astype(int)
    pair.groupby(keys).agg(trials=('hit','size'),detected=('hit','sum')).to_csv(
        ROOT/f'{name}_paired.csv')
    print(results)


if __name__ == '__main__':
    main(sys.argv[1],'--late' in sys.argv,'--restore' in sys.argv)
