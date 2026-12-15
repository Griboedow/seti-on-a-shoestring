"""Pass ordinary stellar contacts through the frozen step estimator.

The example in contacts.md uses t = (arange(5400)*1.0001 + .123)*STEP,
a = .2 d, c = a + P/2, wide separation 2*s/(1+k), j = 1 and the central
depths from the circular, unilluminated binaries.binary model at omega = 0.
"""
import hashlib

import numpy as np
import pandas as pd

from eclipse import STEP, overlap, sep, wrap
from edges import edges, read_orbit
from retrieve import ROOT, light, name, save, verify


def stars(t, row):
    """Five subexposures per cadence, normalized to the published central depths."""
    orb = read_orbit(row)

    def profile(r):
        return overlap(r, orb.k) * (1.0 - 0.30 * np.minimum(1.0, r)**2)

    central = profile(orb.b / orb.s)
    flux = np.ones_like(t, dtype=float)
    for j, depth in enumerate((row.depth_a, row.depth_c)):
        for sub in (-0.4, -0.2, 0.0, 0.2, 0.4):
            dt = wrap((t + sub * STEP - orb.centre(j)) / orb.p) * orb.p
            # The circular separation has the same minimum half an orbit later.
            use = np.abs(dt) < 0.25 * orb.p
            r = sep(dt[use], orb.p, orb.b) / orb.s
            flux[use] -= 0.2 * depth * profile(r) / central
    return flux


def diagnostic(t, row):
    orb = read_orbit(row)
    d = orb.s * (1.0 - orb.k) / (1.0 + orb.k)
    contact = orb.half(d) / STEP if d > orb.b else np.nan
    narrow = row.narrow / STEP
    y = stars(t, row)

    def response(j, width):
        if not len(t):
            return np.nan
        # Noise affects only the unused uncertainty, never the step weights.
        a, _, count = edges(t, y, orb, j, [width], row.noise)
        return 1e6 * a[0].mean() if count.min() >= 2 else np.nan

    return dict(tic=row.tic, sector=row.sector, contact_frames=contact,
                narrow_frames=narrow, offset_frames=narrow - contact,
                inner_ppm=response(1 - int(row.j), row.narrow),
                outer_ppm=response(int(row.j), row.wide))


def run():
    verify()
    predictions = pd.read_csv(ROOT / 'predictions.csv')
    assert len(predictions) == predictions.tic.nunique() == 16
    records = []
    for row in predictions.itertuples(index=False):
        path, _ = name(row.tic, row.sector)
        assert hashlib.sha256(path.read_bytes()).hexdigest() == row.sha256
        # Reuse the validation timestamp and finite-data mask only.
        t, _, _ = light(row, late=True)
        records.append(diagnostic(t, row))
    verify()
    save(pd.DataFrame(records), 'contacts.csv')


if __name__ == '__main__':
    run()
