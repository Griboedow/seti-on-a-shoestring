"""Insert each edge pair one event at a time. The calibration windows never overlap it."""
import numpy as np
import pandas as pd
from model import CENTER, EDGES, ROOT, WIDTH, choose, events, excess, read

MODELS = ['opaque', 'half_opacity', 'post_shift', 'uniform_disk', 'before_only', 'outer_image']


def disk_loss(z, u0, order=16, size=.20):
    """Integrate the blocked negative image over a uniform source disk in u0 units.

    The edges are circular in the lens plane. Their preimages are circular in
    the source plane, so choose the polar origin in angle along the radius.
    """
    shifted = np.unique(EDGES)
    limits = np.hypot(1., shifted)
    idx = np.searchsorted(shifted, EDGES)
    a, w = np.polynomial.legendre.leggauss(order)
    dr = size*np.sqrt((1+a)/2)
    na = 4*order
    co = np.cos((np.arange(na)+.5)*np.pi/na)
    result = np.empty((len(CENTER), len(z)))
    for start in range(0, len(z), 384):
        sl = slice(start, start+384)
        center = np.hypot(1., z[sl])
        c = center[:, None, None]
        d = dr[None, :, None]
        r = np.sqrt(c*c+d*d+2*c*d*co)
        weight = excess(r*u0)*w[None, :, None]/(2*na)
        # One weighted histogram per exposure solves all 42 annuli together.
        stride = len(limits)+1
        position = np.searchsorted(limits, r)+stride*np.arange(len(c))[:, None, None]
        hist = np.bincount(position.ravel(), weights=weight.ravel(), minlength=len(c)*stride)
        integral = np.cumsum(hist.reshape(len(c), stride), axis=1)
        blocked = integral[:, idx[:, 1]]-integral[:, idx[:, 0]]
        result[:, sl] = (.5*blocked/excess(center*u0)[:, None]).T
    return result


def signals(obs, u0):
    z = obs.z
    late = obs.rows.sign.to_numpy(int) == 1
    def mark(x):
        return abs(x[None, :]-CENTER[:, None]) <= WIDTH[:, None]/2
    hit = mark(z)
    return dict(opaque=.5*hit, half_opacity=.25*hit, post_shift=.5*mark(z-.2*late),
                uniform_disk=disk_loss(z, u0), before_only=.5*hit*~late,
                outer_image=hit*(.5+1/excess(u0*np.hypot(1., z))))


def correct(j, k):
    left = min(EDGES[j, 0], EDGES[k, 0])
    right = max(EDGES[j, 1], EDGES[k, 1])
    inter = min(EDGES[j, 1], EDGES[k, 1])-max(EDGES[j, 0], EDGES[k, 0])
    return inter >= .5*(right-left)-1e-12


def run_event(r, other):
    pre, post, color = [read(r, part)[0] for part in ('pre', 'post', 'V')]
    injected = [signals(test, r.u) for test in (pre, post, color)]
    for model in MODELS:
        a, b, v = [x[model] for x in injected]
        first, late, blue = pre.measure(a), post.measure(b), color.measure(v)
        picked = choose(first)
        for k, j in enumerate(picked):
            covered = bool(pre.mask[k] and post.mask[k])
            result = dict(event=r.event, width=WIDTH[k], z=CENTER[k], model=model,
                both_i=covered, all_bands=covered and color.mask[k], chosen=False, overlap=False,
                i_match=False, i_pass=False, color_match=False, full_pass=False)
            if j >= 0 and first[2][k, j]:
                x = first[1][k, j]
                ahead = other.match & ((other.score > x+1e-9) |
                           ((abs(other.score-x) <= 1e-9) & (other.event < r.event)))
                selected = ahead.sum() < 6
                near = bool(selected and correct(j, k))
                pair = bool(near and late[2][k, j])
                confirmed = pair and post.rank(j, int(r.code[2:]), b[k]) <= .008
                chromatic = bool(pair and blue[2][k, j])
                result.update(chosen=selected, overlap=near, i_match=pair,
                              i_pass=confirmed, color_match=chromatic, full_pass=confirmed and chromatic)
            yield result


def main():
    original = pd.read_csv(ROOT/'early.csv').query('covered')
    records = []
    for i, r in enumerate(events().itertuples()):
        records.extend(run_event(r, original[original.event != r.event]))
        if i % 10 == 0:
            print(i, r.event, flush=True)
    table = pd.DataFrame(records)
    counts = dict(trials=('z', 'size'), **{key: (key, 'sum') for key in list(table.columns)[4:]})
    for name, keys in [('recovery', ['model']), ('width', ['model', 'width']),
                       ('sensitivity', ['event', 'model'])]:
        result = table.groupby(keys).agg(**counts)
        result.to_csv(ROOT/f'{name}.csv')
        if name != 'sensitivity':
            print(result.to_string(), flush=True)


if __name__ == '__main__':
    main()
