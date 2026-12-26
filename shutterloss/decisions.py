"""Cross-sector depth transfer and recovery of a repeated injected signal."""
import sys
import pandas as pd

from acquire import ROOT

KEYS = ['tic','sign','sector','cadence','time','camera','ccd','x','y','depth','loss','score']
PAIR = ['tic','sign','early','late','ratio','changed_detector','changed_pixels']


def predict(events):
    good = events[(events.survives==1) & (events.crowd>=.5)]
    return good.sort_values(['score','time'],ascending=[False,True]).drop_duplicates(
        ['tic','sign'])[KEYS]


def check(early,late):
    selected = []
    for r in early.itertuples():
        good = late[(late.tic==r.tic)&(late.sign==r.sign)&(late.survives==1)&(late.crowd>=.5)]
        matching = good[good.depth.between(.75*r.depth,1.25*r.depth)]
        for t in matching.itertuples():
            selected.append(dict(tic=t.tic,sign=t.sign,early=r.cadence,late=t.cadence,
                ratio=t.depth/r.depth,changed_detector=int((r.camera,r.ccd)!=(t.camera,t.ccd)),
                changed_pixels=int((t.x,t.y)!=(r.x,r.y))))
    return pd.DataFrame(selected,columns=PAIR)


def sensitivity(stages):
    records = [pd.read_csv(ROOT/f'{stage}_trials.csv.gz') for stage in stages]
    keys = ['group','level','through']
    if any(len(r)==0 for r in records):
        return
    total = pd.concat([r.assign(stage=s) for s,r in zip(stages,records)])
    table = total.groupby(['stage']+keys).agg(trials=('ok','size'),detected=('ok','sum'))
    table.to_csv(ROOT/(stages[0]+'_recovery.csv' if len(stages)==1 else 'recovery.csv'))
    print(table)
    if len(stages)==2:
        keep = [r[r.crowd>=.5] for r in records]
        a = keep[0].merge(keep[1],on=keys+['tic','trial'],suffixes=('_early','_late'))
        a['pair'] = ((a.ok_early==1)&(a.ok_late==1)&a.depth_late.between(
            .75*a.depth_early,1.25*a.depth_early)).astype(int)
        a.groupby(keys).agg(targets=('tic','nunique'),trials=('pair','size'),
                            repeated=('pair','sum')).to_csv(ROOT/'paired_recovery.csv')


def main(late):
    first = predict(pd.read_csv(ROOT/'early_events.csv'))
    text = first.to_csv(index=False,float_format='%.12g')
    file = ROOT/'forecast.csv'
    print(first)
    if not late:
        file.write_text(text)
        sensitivity(['early'])
    else:
        assert file.read_text()==text
        results = check(first,pd.read_csv(ROOT/'late_events.csv'))
        print(results)
        results.to_csv(ROOT/'validation.csv',index=False)
        sensitivity(['early','late'])


if __name__ == '__main__':
    main('--late' in sys.argv)
