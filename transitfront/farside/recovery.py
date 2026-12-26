"""Inject known I positions and opposite- or same-star color predictions."""
from types import SimpleNamespace
import numpy as np
import pandas as pd
from model import ROOT, Trials, FMT, distance, load, direct_depth
from validate import color, design, later


def trial(r, early, late, blue, ordered):
    grid = Trials(early, r.phase, r.w1, r.w2)
    assert len(grid.lag) == r.trials
    rng = np.random.default_rng(100000+int(r.id[-5:]))
    j = int(rng.integers(len(grid.lag)))
    lag = grid.lag[j]
    l = design(late, r, lag) if late else None
    v = design(blue, r, lag) if blue else None
    late_ok = bool(l and l[1].min() >= 4 and np.linalg.cond(l[0].T @ l[0]) < 1e9)
    v_ok = bool(v and v[1].min() >= 2 and np.linalg.cond(v[0].T @ v[0]) < 1e9)
    for k in (.10, .30):
        direct = np.array([r.primary, r.secondary])
        loss = k*direct[::-1]
        candidate = grid.choose(grid.x[j, :, 2:] @ loss)
        nominated = near = i_pass = False
        proposed = None
        if candidate:
            score = candidate['score']
            higher = (ordered.score > score) | ((ordered.score == score) & (ordered.id < r.id))
            nominated = int((higher & (ordered.id != r.id)).sum()) < 8
            near = bool(nominated and distance(candidate['lag']-lag) <= .01000001)
            proposed = SimpleNamespace(id=r.id, phase=r.phase, w1=r.w1, w2=r.w2, **candidate)
            if near and l:
                i_pass = later(late, proposed, l[0][:, 2:] @ loss)['i_pass']
        report = dict(id=r.id, lag=lag, k=k, late=late_ok, v=v_ok, both=late_ok and v_ok,
                      nominated=nominated, near=near, i_pass=i_pass,
                      color_distance=np.nan, recovered=False, same_pass=False)
        if v:
            x = v[0]
            direct_v = direct_depth(x, blue.y)
            swapped = x[:, 2:] @ (k*direct_v[::-1])
            ordinary = x[:, 2:] @ (loss*direct_v/direct)
            if v_ok:
                report['color_distance'] = np.linalg.norm(swapped-ordinary)
            if i_pass:
                report['recovered'] = color(blue, proposed, swapped)['v_pass']
                report['same_pass'] = color(blue, proposed, ordinary)['v_pass']
        yield report


def main():
    table = pd.read_csv(ROOT/'early.csv')
    chosen = table.query('trials > 0')
    all_stars = {r.id: r for r in chosen.itertuples()}
    late = dict(load('late', all_stars))
    blue = dict(load('V', all_stars))
    rows = []
    for i, (name, data) in enumerate(load('early', all_stars)):
        if i % 100 == 0:
            print(i, name, flush=True)
        rows.extend(trial(all_stars[name], data, late.get(name), blue.get(name), table))
    frame = pd.DataFrame(rows)
    assert len(frame) == 2*len(chosen)
    frame['distinguish'] = frame.color_distance >= 2
    record = frame.groupby('k').agg(stars=('id', 'size'),
        **{key: (key, 'sum') for key in ['late', 'v', 'both', 'nominated', 'near', 'i_pass',
                                            'distinguish', 'recovered', 'same_pass']},
        median_distance=('color_distance', 'median'))
    print(record.to_string())
    frame.to_csv(ROOT/'insertions.csv', index=False, float_format=FMT)
    record.to_csv(ROOT/'recovery.csv', float_format=FMT)


if __name__ == '__main__':
    main()
