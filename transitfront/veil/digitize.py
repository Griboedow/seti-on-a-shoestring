"""Translate manually read marker positions from AS-049 Figure 1 to rough depths."""
import numpy as np
import pandas as pd
from PIL import Image

from archive import ROOT, checked, FMT
from envelope import bounds, loss, depth

X_SCALE = .786
X_ZERO = 570.
G_ZERO, G_SCALE = 523., 2798.
W_ZERO, W_SCALE = 1568., 3480.


def markers():
    figure = checked('fig1_kic8633785_decade.png')
    with Image.open(figure) as image:
        assert image.size == (3900, 2250)
        rgb = np.asarray(image)[:, :, :3]
    records = pd.read_csv(ROOT/'positions.csv')
    check = []
    for row in records.itertuples():
        x, y = row.x, row.y
        neighborhood = rgb[y-11:y+12, x-11:x+12]
        if row.band == 'G':
            matches = np.all(neighborhood < 48, axis=2)
        else:
            color = (148, 103, 189) if row.band == 'W1' else (140, 86, 75)
            matches = np.all(neighborhood == color, axis=2)
        assert matches.sum() >= 10
        check.append(matches.sum())
    records['pixels'] = check
    records['mjd'] = 57000+(records.x-X_ZERO)/X_SCALE
    records['depth'] = np.where(records.band == 'G', (records.y-G_ZERO)/G_SCALE,
                                 (records.y-W_ZERO)/W_SCALE)
    return records


def main():
    data = markers()
    data.to_csv(ROOT/'markers.csv', index=False, float_format=FMT)
    gs = data[data.band == 'G']
    out = []
    for ir in data[data.band != 'G'].itertuples():
        optical = gs[abs(gs.mjd-ir.mjd) <= .25*365.25]
        row = dict(band=ir.band, mjd=ir.mjd, infrared=ir.depth, n=len(optical))
        if len(optical):
            g = optical.depth.median()
            proxy, laws = ('Spit36', ('quad', 'four')) if ir.band == 'W1' else ('Spit45', ('quad',))
            x = loss(np.array([g, g-.02, optical.depth.min()-.02]))
            lo, _, _ = bounds('KIC', 'Kepler', proxy, x, laws)
            lower = depth(lo)
            row.update(optical=g, required=lower[0], min_blend=max(0., 1-loss(ir.depth)/lo[0]),
                       margin=lower[0]-ir.depth, stressed=lower[1]-ir.depth-.02,
                       lowest_marker=lower[2]-ir.depth-.02)
        out.append(row)
    summary = pd.DataFrame(out)
    print(summary.round(4).to_string(index=False))
    summary.to_csv(ROOT/'epoch.csv', index=False, float_format=FMT)


if __name__ == '__main__':
    main()
