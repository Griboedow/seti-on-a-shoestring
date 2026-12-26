"""Check whether rapid changes or measurement errors could account for the colors."""
import numpy as np
import pandas as pd

from archive import FMT, ROOT
from envelope import bounds, depth, loss
from forecast import photometry, ztf


def main():
    data = photometry()
    close = pd.read_csv(ROOT/'pairs.csv')
    close = close[close.test & (abs(close.lag_days)*24 <= 2)].copy()
    for b in ('g', 'r'):
        d = ztf(data, b)
        err = d.groupby(np.floor(d.mjd)).mag_err.max()
        mjd = close.date+close.lag_days if b == 'g' else close.date
        close[f'err_{b}'] = np.floor(mjd).map(err)
    assert np.all(np.isfinite(close.err_r+close.err_g))
    for k in (2, 3):
        ref = close.r_depth+.10+np.maximum(.05, k*close.err_r)
        anchor = close.r_anchor-.05-close.r_base+.10
        x = np.minimum(1., loss(ref)/loss(anchor))
        hi = bounds('J1812', 'Sloanr', 'Sloang', x)[1]
        close[f'gap_{k}err'] = close.g_depth-.10-np.maximum(.05, k*close.err_g)-depth(hi)
    keep = ['date', 'lag_days', 'r', 'g', 'err_r', 'err_g', 'excess',
            'stress_gap', 'gap_2err', 'gap_3err']
    print(close[keep].round(5).to_string(index=False))
    print((close[keep[-4:]] > 0).sum())
    close[keep].to_csv(ROOT/'quick.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
