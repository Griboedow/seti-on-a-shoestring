"""Freeze early image forecasts, then score later quarters and summarize sensitivity."""
import sys
import numpy as np
import pandas as pd

from acquire import ROOT
from pixels import DT

FIELDS = ['kepid', 'test', 'channel', 'quarter', 'cadence', 'phase', 'weak']


def predict(events):
    candidates = events[events.match == 1]
    outside = candidates[candidates.test == 'outside'].sort_values(
        ['weak','time'],ascending=[False,True]).drop_duplicates('kepid')
    outside = outside.sort_values(['weak','kepid'],ascending=[False,True]).head(10)
    centers = candidates[candidates.test == 'center']
    many = centers.groupby('kepid').orbit.nunique()
    nominees = set(many[many >= 2].index) - set(candidates[candidates.test == 'opposite'].kepid)
    selected = centers[centers.kepid.isin(nominees)].sort_values('time').drop_duplicates('kepid')
    return pd.concat([outside,selected])[FIELDS].reset_index(drop=True)


def later_score(phase, period, events):
    shifts = (phase + np.arange(10000)/10000) % 1.
    # Require two distinct orbits. Repeated exposures in one orbit count only once.
    strongest = np.zeros_like(shifts)
    second = np.zeros_like(shifts)
    for _, g in events.groupby('orbit'):
        scores = np.zeros_like(shifts)
        for e in g.itertuples():
            offset = abs((e.phase-shifts+.5)%1.-.5)*period
            scores = np.maximum(scores, np.where(offset <= 1.5*DT, e.weak, 0.))
        second = np.maximum(second, np.minimum(strongest, scores))
        strongest = np.maximum(strongest, scores)
    return second[0], np.mean(second >= second[0])


def validate(early, late, forecasts):
    periods = pd.read_csv(ROOT/'hosts.csv').set_index('kepid').koi_period
    n = (forecasts.test == 'outside').sum()
    rows = []
    for r in forecasts.itertuples():
        e = early[(early.kepid == r.kepid) & (early.match == 1)]
        b = late[(late.kepid == r.kepid) & (late.match == 1)]
        row = dict(kepid=r.kepid, test=r.test)
        if r.test == 'outside':
            b = b[(b.test == 'outside') & (b.channel != r.channel)]
            stat, rank = later_score(r.phase, periods[r.kepid], b)
            row.update(second=stat, rank=rank, adjusted=min(1., n*rank),
                       image_repeat=stat>0, needs_raw=(stat>0 and n*rank<=.025))
        else:
            c = b[b.test == 'center']
            channels = set(c.channel) | set(e[e.test == 'center'].channel)
            repeat = c.orbit.nunique() >= 2
            row.update(image_repeat=repeat, needs_raw=(repeat and len(channels)>=2
                                                       and not (b.test == 'opposite').any()))
        rows.append(row)
    result = pd.DataFrame(rows, columns=['kepid','test','second','rank','adjusted',
                                         'image_repeat','needs_raw'])
    result.to_csv(ROOT/'validation.csv', index=False)
    print(result)


def recovery():
    trials = pd.concat([pd.read_csv(ROOT/f'{stage}_injections.csv.gz').assign(stage=stage)
                        for stage in ('early','late')])
    totals = []
    for (model, test, level), group in trials.groupby(['model','test','level']):
        possible = found = 0
        for _, runs in group.groupby(['kepid','phase']):
            early, late = runs[runs.stage=='early'], runs[runs.stage=='late']
            for column in ('trials','hits'):
                first = early[early[column] > 0].sort_values('quarter')
                last = late[late[column] > 0]
                if not len(first):
                    continue
                if test == 'outside':
                    match = any(last[last.channel != ch][column].sum() >= 2
                                for ch in first.channel.unique())
                else:
                    channels = set(first.channel) | set(last.channel)
                    match = first[column].sum() >= 2 and last[column].sum() >= 2 and len(channels) >= 2
                if column == 'trials':
                    possible += int(match)
                else:
                    found += int(match)
        totals.append(dict(model=model,test=test,level=level,exposures=group.trials.sum(),
                           hits=group.hits.sum(),schedules=group.groupby(['kepid','phase']).ngroups,
                           covered=possible,repeated=found))
    summary = pd.DataFrame(totals)
    print(summary.to_string(index=False))
    summary.to_csv(ROOT/'recovery.csv',index=False)


def main(test):
    early = pd.read_csv(ROOT/'early_events.csv')
    forecasts = predict(early)
    print('Early forecasts', forecasts)
    text = forecasts.to_csv(index=False, float_format='%.13g')
    p = ROOT/'forecast.csv'
    if not test:
        p.write_text(text)
        return
    if text != p.read_text():
        raise ValueError('Forecast changed')
    validate(early, pd.read_csv(ROOT/'late_events.csv'), forecasts)
    recovery()


if __name__ == '__main__':
    main('--late' in sys.argv)
