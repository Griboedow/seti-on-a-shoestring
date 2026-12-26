"""Small tests of the two-pixel requirement, timing votes, and archived counts."""
import numpy as np
import pandas as pd

from acquire import ROOT
from decisions import later_score, predict
from pixels import measure, outside
from scan import accepted


def verify():
    t = np.array([[8., 4., 4., 2.]])
    noise = np.ones(4)
    for left, right, expected in [(t[:, 0:1]*np.array([[1.,0.,0.,0.]]), t*np.array([[0,1,1,1]]), True),
                                  (t,t*0.,False), (t*0.,t,False),
                                  (np.array([[50.,0.,0.,0.]]), t*0.,False)]:
        m = measure(right, left, t, noise)
        assert bool(accepted('center',m)[0]) == expected
        assert bool(accepted('outside',m)[0]) == expected
    n = np.arange(120)
    keep = (n != 60)
    idx, b = outside(n[keep], np.c_[n[keep], n[keep]], np.ones(119,bool), np.ones(119), .1)
    assert 60 not in n[keep][idx]
    np.testing.assert_array_equal(b[n[keep][idx] == 50], [[50.,50.]])
    events = pd.DataFrame(dict(phase=[.999,0.],orbit=[1,1],weak=[7.,6.]))
    assert later_score(0.,20.,events) == (0.,1.)
    events.loc[1,'orbit'] = 2
    s, p = later_score(0.,20.,events)
    assert s == 6 and 0 < p < .005
    if (ROOT/'forecast.csv').exists():
        e = pd.read_csv(ROOT/'early_events.csv')
        assert predict(e).to_csv(index=False,float_format='%.13g') == (ROOT/'forecast.csv').read_text()
    for stage in ('early', 'late'):
        if not (ROOT/f'{stage}_coverage.csv').exists():
            continue
        src = pd.read_csv(ROOT/f'{stage}_files.csv')
        c = pd.read_csv(ROOT/f'{stage}_coverage.csv')
        e = pd.read_csv(ROOT/f'{stage}_events.csv')
        assert len(c) == (src.status=='ok').sum()
        assert len(src) == 199*8 and not src.duplicated(['kepid','quarter']).any()
        for test in ('outside','opposite','center'):
            values = c[[test+'_'+k for k in ('n','flag','power','split','consistent','good','match')]].sum()
            assert np.all(np.diff(values) <= 0)
            assert values.iloc[-1] == e[e.test==test].match.sum()
    print('Checked image splitting, cadence gaps, wrapped phases and available result tables.')


if __name__ == '__main__':
    verify()
