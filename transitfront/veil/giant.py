"""Use direct Gaia transits to set infrared bounds before measuring the second giant."""
import numpy as np
import pandas as pd
import raw
from archive import FMT, ROOT
from envelope import bounds, depth, loss


def region(frame, target):
    start, stop = (58300., 59215.) if target == raw.FIRST else (58530., 59250.)
    return frame.mjd.between(start, stop)


def min_ir(mag, band):
    if band == 1:
        proxy, laws = 'Spit36', ('quad', 'four')
    else:
        proxy, laws = 'Spit45', ('quad',)
    return depth(bounds('KIC', 'Kepler', proxy, np.maximum(0., loss(mag)), laws)[0])


def forecast(target):
    raw.use(target)
    d = raw.gaia()
    mask = region(d, target)
    color_cut = mask & (d.g >= .05) & np.isfinite(d.bp+d.rp)
    grouped = d[color_cut]
    assert len(grouped)
    r = grouped.rp.median()
    x = loss(np.array([r, r+.02]))
    _, hi, n = bounds('KIC', 'I', 'B', x, ('quad',))
    blue = grouped.bp.median()
    table = dict(star=raw.ID, epochs=len(d), window=int(mask.sum()), ncolors=int(color_cut.sum()),
                 g_median=d[mask].g.median(), rp=r, bp=blue, bp_limit=depth(hi[0]),
                 gap=blue-depth(hi[0]), stress=blue-.02-depth(hi[1]), atmospheres=n)
    for band in [1, 2]:
        limits = min_ir(np.r_[d.g, table['g_median']], band)
        d[f'min_w{band}'] = limits[:-1]
        table[f'min_w{band}'] = limits[-1]
    d.to_csv(ROOT/f'{raw.LABEL}_gaia.csv', index=False, float_format=FMT)
    return table


if __name__ == '__main__':
    data = pd.DataFrame([forecast(t) for t in (raw.FIRST, raw.SECOND)])
    print(data.round(5).to_string(index=False))
    data.to_csv(ROOT/'bp.csv', index=False, float_format=FMT)
