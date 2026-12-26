"""Exploratory reverse assignment. Rank only trials with known future coverage."""
import sys

import numpy as np
import pandas as pd
from model import CENTER, COEF, EDGES, ROOT, WIDTH, choose, events, radius, read, upper_rank
from recovery import correct
from search import freeze


def remaining():
    skip = set(pd.read_csv(ROOT/'predictions.csv').event)
    return events().query('event not in @skip')


def masked(r):
    train = read(r, 'post', reverse=True)[0]
    mask = read(r, 'pre', reverse=True, mask_only=True)[0]
    if len(mask.rows):
        assert np.all(mask.rows.y == 0) and mask.rows.mag.isna().all()
    train.mask &= mask.mask
    return train


def predict():
    records = []
    for r in remaining().itertuples():
        train = masked(r)
        score = train.measure()
        j = choose(score)[0]
        record = dict(event=r.event, template=j, **train.report(j, score))
        if j >= 0:
            outer, inner = radius(r.u, EDGES[j])
            record.update(z=CENTER[j], width=WIDTH[j], t_pre=r.t0-CENTER[j]*r.ts,
                          t_post=r.t0+CENTER[j]*r.ts, duration=WIDTH[j]*r.ts,
                          inner=inner, outer=outer)
        records.append(record)
    early = pd.DataFrame(records)
    selected = early.query('covered').sort_values(['match', 'score', 'event'],
                                                ascending=[False, False, True]).head(6)
    return early, selected


def additions(row, train, test, other):
    for model in ['opaque', 'half_opacity', 'before_only']:
        def signal(result):
            hit = abs(result.z[None, :]-CENTER[:, None]) <= WIDTH[:, None]/2
            return (.25 if model == 'half_opacity' else .5)*hit
        a, b = signal(train), signal(test)
        if model == 'before_only':
            b[:] = 0.
        first, late = train.measure(a), test.measure(b)
        for k, j in enumerate(choose(first)):
            result = dict(event=row.event, model=model, available=train.mask[k],
                          chosen=False, overlap=False, i_match=False, i_pass=False)
            if j >= 0 and first[2][k, j]:
                x = first[1][k, j]
                ahead = other.match & ((other.score > x+1e-9) |
                           ((abs(other.score-x) <= 1e-9) & (other.event < row.event)))
                selected = ahead.sum() < 6
                near = bool(selected and correct(j, k))
                pair = bool(near and late[2][k, j])
                confirmed = pair and test.rank(j, int(row.code[2:]), b[k]) <= .008
                result.update(chosen=selected, overlap=near, i_match=pair, i_pass=confirmed)
            yield result


def test(early, selected):
    checks, recovery = [], []
    selected = selected.set_index('event')
    for r in remaining().itertuples():
        train = masked(r)
        late = read(r, 'pre', reverse=True)[0]
        assert not (train.mask & ~late.mask).any()
        if r.event in selected.index:
            ref = selected.loc[r.event]
            j = int(ref.template)
            result = late.report(j, late.measure())
            assert result['covered']
            seed = int(r.code[2:])
            rank = late.rank(j, seed)
            contrast = (COEF @ late.matrix[j])*np.clip(late.d, -1.5, 1.5)
            group = np.unique(np.floor(late.rows.t.to_numpy()), return_inverse=True)[1]
            nights = np.bincount(group, contrast)
            shared_rank = upper_rank(nights[nights != 0], seed)
            color = read(r, 'V')[0]
            info = color.report(j, color.measure())
            checks.append(dict(event=r.event, **result, rank=rank, shared_rank=shared_rank,
                    i_pass=bool(ref.match and result['match'] and rank <= .008),
                    v_covered=info['covered'], v_center=info['center'], v_match=info['match']))
        other = early[(early.event != r.event) & early.covered]
        recovery.extend(additions(r, train, late, other))
    tally = pd.DataFrame(recovery)
    out = tally.groupby('model').agg(trials=('model', 'size'),
                **{k: (k, 'sum') for k in tally.columns[2:]})
    return pd.DataFrame(checks), out.reset_index()


if __name__ == '__main__':
    locked = '--validate' in sys.argv
    all_events, predictions = predict()
    print(len(all_events), all_events.covered.sum(), all_events.match.sum(), all_events.trials.sum())
    print(predictions.round(4).to_string(index=False), flush=True)
    freeze(ROOT/'alternate.csv', all_events, locked)
    freeze(ROOT/'alternate_predictions.csv', predictions, locked)
    if locked:
        checks, recovery = test(all_events, predictions)
        freeze(ROOT/'alternate_checks.csv', checks)
        freeze(ROOT/'alternate_recovery.csv', recovery)
        print(checks.round(4).to_string(index=False))
        print(recovery.to_string(index=False))
