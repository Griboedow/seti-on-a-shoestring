"""Fit discovery events. Open post-peak I with --post and V with --color."""
import sys

import numpy as np
import pandas as pd
from model import CENTER, EDGES, ROOT, WIDTH, choose, events, radius, read

FMT = '%.10g'


def discovery():
    records = []
    for r in events().itertuples():
        pre, _ = read(r, 'pre')
        m = pre.measure()
        j = choose(m)[0]
        row = dict(event=r.event, template=j, **pre.report(j, m))
        if j >= 0:
            outer, inner = radius(r.u, EDGES[j])
            row.update(z=CENTER[j], width=WIDTH[j], t_pre=r.t0-CENTER[j]*r.ts,
                       t_post=r.t0+CENTER[j]*r.ts, duration=WIDTH[j]*r.ts,
                       inner=inner, outer=outer)
        records.append(row)
    data = pd.DataFrame(records)
    selected = data.query('covered').sort_values(['match', 'score', 'event'],
                                                ascending=[False, False, True]).head(6)
    return data, selected


def freeze(path, frame, check=False):
    snapshot = frame.to_csv(index=False, float_format=FMT)
    if check:
        assert path.read_text() == snapshot
    else:
        path.write_text(snapshot)


def transfer(selected, part):
    records, mismatches = [], []
    candidates = selected.set_index('event')
    for r in events().itertuples():
        test, _ = read(r, part)
        result = test.measure()
        for trial in selected.itertuples():
            j = trial.template
            if trial.event != r.event:
                mismatches.append(dict(event=trial.event, other=r.event, covered=test.mask[j],
                                  match=result[2][0, j]))
                continue
            raw = test.report(j, result)
            out = dict(event=r.event, **raw)
            if part == 'post':
                rank = test.rank(j, int(r.code[2:]))
                out.update(rank=rank, i_pass=bool(trial.match and raw['match'] and rank <= .008))
            else:
                out.update(passed=bool(candidates.at[r.event, 'i_pass'] and raw['match']))
            records.append(out)
    pairs = pd.DataFrame(mismatches).groupby('event').agg(
        other=('other', 'size'), other_covered=('covered', 'sum'), other_matches=('match', 'sum'))
    return pd.DataFrame(records).merge(pairs, on='event', validate='1:1')


def main(post=False, blue=False):
    full, pred = discovery()
    print(len(full), 'events', full.covered.sum(), 'covered', full.match.sum(), 'matches')
    print(pred.round(4).to_string(index=False), flush=True)
    freeze(ROOT/'early.csv', full, post or blue)
    freeze(ROOT/'predictions.csv', pred, post or blue)
    if not (post or blue):
        return
    check = transfer(pred, 'post')
    print(check.round(4).to_string(index=False), flush=True)
    freeze(ROOT/'post.csv', check, blue)
    if blue:
        color = transfer(pred.merge(check[['event', 'i_pass']], on='event'), 'V')
        print(color.round(4).to_string(index=False), flush=True)
        freeze(ROOT/'color.csv', color)


if __name__ == '__main__':
    main('--post' in sys.argv, '--color' in sys.argv)
