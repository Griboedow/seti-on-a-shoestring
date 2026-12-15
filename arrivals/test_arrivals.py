"""Numerical checks using synthetic signals and the frozen position list."""
from types import SimpleNamespace
from unittest import TestCase

import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
from astropy.time import Time

from geometry import PALOMAR
from ground import SCALE, measure, mjd
from mirror import extract
from tess import ZERO, Series, components, design, fit, nominate, overlap, randomization, score


class Checks(TestCase):
    def setUp(self):
        self.t = np.arange(-7200., 7201., 120.)
        self.lc = Series(self.t, np.tile([900., 1300.], (len(self.t), 1)), 4.5)

    def test_fractional_integration_and_swapped_times(self):
        t = np.linspace(-60, 60, 31)
        coverage = overlap(self.t[:, None] - t)
        np.testing.assert_allclose(coverage.sum(0), 1.5)
        y, b = components(self.lc, t, t+300, (t, np.tile([45., 65.], (len(t), 1))))
        np.testing.assert_allclose(y[:, :2], .05)
        np.testing.assert_allclose(y[:, 3], 0, atol=1e-12)
        np.testing.assert_allclose(b, np.tile([900., 1300.], (len(t), 1)))
        self.assertTrue(np.all(score(np.stack([y, y], axis=1)) >= 4))

    def test_missing_cadence_rejected(self):
        ok = self.t != 0
        curve = Series(self.t[ok], self.lc.counts[ok], 4.5)
        y, _ = fit(curve, np.array([0., 45., 1234.]))
        self.assertTrue(np.isnan(y[:2]).all())
        self.assertTrue(np.isfinite(y[-1]).all())

    def test_cross_night_shifts(self):
        a = np.zeros((2, 41))
        a[0, ZERO] = a[1, ZERO+1] = 4
        _, p = randomization(a, np.array([0, 0]))
        self.assertLess(abs(p - 2/41), .007)
        _, p = randomization(np.ones_like(a), np.array([0, 1]))
        self.assertEqual(p, 1)

    def test_coordinates_and_independence(self):
        b, pairs, _, t, swap = design()
        ix = pairs.to_numpy()
        ground = b.obsjd.to_numpy()[ix]
        corrected = b.btjd.to_numpy()[ix]
        np.testing.assert_allclose(ground + swap/86400, ground[:, ::-1])
        self.assertLessEqual(np.abs((corrected-2800)*86400 - t[:, None]).max(), 15)
        self.assertGreaterEqual(abs(swap).min(), 240)
        self.assertTrue((abs(b.Camera.to_numpy()[ix[:, 0]] - b.Camera.to_numpy()[ix[:, 1]]) >= 2).all())
        selected = nominate(b, pairs, np.ones(len(ix), bool), np.ones(len(ix)))
        self.assertEqual(len(selected), 12)
        x = b.loc[ix[selected].ravel()]
        self.assertEqual((x.TICID.nunique(), x.expid.nunique()), (24, 24))

    def test_comparison_photometry(self):
        row = design()[0].iloc[0]
        center = mjd(row)
        records = []
        for i in range(10):
            for dt in [0, *range(-60, -39)]:
                # All stars share a 2% offset, and the target has 5% more.
                excess = (0.02 + (i == 0)*.05) * (dt == 0)
                records.append(dict(oid=100+i, dec=row.Dec + i*10/3600, ra=row.RA,
                                    mag=15+i/10-np.log1p(excess)/SCALE, magerr=.01,
                                    field=row.field, ccdid=row.ccdid, qid=row.qid,
                                    filtercode=row.filtercode, expid=row.expid + dt,
                                    catflags=0, mjd=center+dt))
        data = pd.DataFrame(records)
        result, controls = measure(data, row)
        self.assertAlmostEqual(result["corrected"], .05)
        self.assertAlmostEqual(result["control"], .02)
        self.assertEqual(result["n"], 21)
        self.assertEqual([r["oid"] for r in controls], list(range(101,109)))
        data.loc[0, "catflags"] = 1
        self.assertEqual(measure(data, row)[0]["status"], "no match")

    def test_exact_epoch_and_time_standard(self):
        row = design()[0].iloc[0]
        center = mjd(row)
        coord = SkyCoord(row.RA, row.Dec, unit="deg")
        # Two visits just outside one day count, two just inside do not.
        dates = np.array([0, -1.001, 1.001, -.999, .999, *range(2, 20)]) + center
        when = Time(dates, format="mjd", scale="utc", location=PALOMAR)
        helio = when.light_travel_time(coord, kind="heliocentric").to_value("day")
        series = [dict(mjd=round(t, 5), mag=14., magerr=.01) for t in dates+helio]
        source = SimpleNamespace(ra=row.RA, dec=row.Dec, oid=1234567890123456,
                                 sep=.2, nearest=.8, second=5., mag=14.)
        meta = dict(fieldid=row.field, rcid=(row.ccdid-1)*4 + row.qid-1,
                    filter=row.filtercode, ngoodobs=len(dates))
        item = dict(meta=meta, lc=series)
        result = extract(item, source, row)
        self.assertEqual(result["oid"], source.oid)
        self.assertEqual(result["n"], 20)
        self.assertAlmostEqual(result["excess"], 0.)
        series[0]["mjd"] += 15/86400
        self.assertIsNone(extract(item, source, row))
