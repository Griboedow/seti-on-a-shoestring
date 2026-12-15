"""Split the fastest plotted response into consecutive pairs of gate legs."""
import numpy as np

import measure as m


def split(rows):
    a = np.asarray(rows)
    v, p = a[a[:, 2] == 1, :2].T
    labels, _ = m.direction(v)
    delta = np.diff(v)
    # No plateaus in either fast series. Use turns of the drawn gate alone.
    assert np.all(delta != 0)
    turns = np.flatnonzero(delta[1:]*delta[:-1] < 0)+1
    assert len(turns) == 11 and np.min(abs(v[turns])) > .37
    legs = []
    for lo, hi in zip(turns[:-2:2], turns[2::2]):
        index = slice(lo+1, hi)
        d, _ = m.margins(v[index], p[index], labels[index])
        legs.append(m.rounded(d[35:45]))
    table = np.array(legs, dtype=float)
    count = np.sum(table >= .5, axis=0)
    return dict(separation_pi=legs, covered=int(np.isfinite(table).sum()),
                passing_per_bin=count.tolist(), recurring=int(np.sum(count >= 4)))


def replay():
    text = m.source(False)
    groups = m.squares(text, m.axes(text))
    out = {panel: split(groups[panel, "0.33"]) for panel in m.PANELS}
    out["passed"] = out["on"]["recurring"] >= 6 and out["off"]["recurring"] == 0
    return out


if __name__ == "__main__":
    result = replay()
    m.save_or_check("repeated.json", result)
    print(result)
