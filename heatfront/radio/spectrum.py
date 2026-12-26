"""Measure the low-frequency counterpart or upper envelope over the moving position."""
import warnings

from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter
from scipy.optimize import least_squares

from lotss import POINTINGS
from measure import Map, projected, scale, fit
from retrieve import ROOT, SCRATCH


class LowMap(Map):
    def __init__(self, name):
        self.name = name
        self.bias = 1/POINTINGS.get(name, 1.)
        self.h = h = fits.getheader(SCRATCH / f"{name}.fits")
        assert h["BUNIT"].strip().lower() == "jy/beam"
        self.mid = Time(h["DATE-OBS"]) if name != "mosaic" else Time("2019-01-01")
        self.ra, self.dec = projected(self.mid)
        self.image = fits.getdata(SCRATCH / f"{name}.fits").squeeze()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            self.wcs = WCS(h).celestial
        self.pix = self.wcs.pixel_scale_matrix*3600
        self.scale = np.sqrt(abs(np.linalg.det(self.pix)))
        self.x, self.y = map(float, self.wcs.world_to_pixel_values(self.ra, self.dec))
        self.maj, self.min = h["BMAJ"]*3600, h["BMIN"]*3600
        self.pa = np.deg2rad(h["BPA"])
        self.dy, self.dx = [m.ravel() for m in np.mgrid[-9:10, -9:10]]

    def positions(self):
        if self.name != "mosaic":
            return [(self.x, self.y)]
        return [self.wcs.world_to_pixel_values(*projected(Time(year, format="jyear")))
                for year in np.arange(2014., 2025., .5)]

    def highest(self, radius):
        x, y = np.mgrid[-radius:radius+.01:.25, -radius:radius+.01:.25]
        mask = np.hypot(x, y) <= radius
        dx, dy = x[mask]/self.scale, y[mask]/self.scale
        return max(np.nanmax(self.fixed(px+dx, py+dy)) for px, py in self.positions())

    def fluxes(self):
        gy, gx = np.mgrid[-12:13, -12:13]*30.
        use = (np.hypot(gx, gy) >= 60) & (np.hypot(gx, gy) <= 360)
        x, y = self.x + gx[use]/self.scale, self.y + gy[use]/self.scale
        data, east, north = self.samples(x, y)
        beam = self.beam(east, north)
        bg = fit(data, beam)
        noise = scale(bg)
        peak = self.fixed(self.x, self.y)
        best = self.highest(2)
        best4 = self.highest(4)
        limit = (best + 4*noise)/.75
        freq = self.h["RESTFRQ"]/1e6
        expected = .5*(freq/3000)**(-.7)
        row = dict(name=self.name, date=self.mid.isot[:10] if self.name != "mosaic" else None,
                   ra=self.ra, dec=self.dec, MHz=freq, noise=noise, peak=peak, peak2=best, peak4=best4,
                   upper=limit, upper4=(best4+4*noise)/.75, predicted=expected,
                   steep_limit=.5*limit/expected, flat_limit=limit, blanks=np.sum(np.isfinite(bg)),
                   blank_median=np.nanmedian(bg))
        for label, amount in [("steep", expected), ("flat", .5)]:
            # Inject the lower expected response with a 2 arcsec displacement.
            ang = np.linspace(0, 2*np.pi, len(x), endpoint=False)
            source = self.beam(east-2*np.sin(ang)[:, None], north-2*np.cos(ang)[:, None])
            got = fit(data + .75*amount*source, beam)
            row[label+"_hits"] = np.sum(got >= 5*noise)
            row[label+"_gain"] = np.nanmedian((got-bg)/(.75*amount))
        return row

    def sources(self):
        assert self.name == "mosaic"
        y, x = np.where((self.image == maximum_filter(self.image, size=21)) & (self.image > .006))
        r = np.hypot(x-self.x, y-self.y)*self.scale
        rows = []
        for xc, yc in zip(x[(r > 30) & (r < 675)], y[(r > 30) & (r < 675)]):
            dx, dy, f = self.relative(xc, yc)
            px, py = np.linalg.solve(self.pix, [dx, dy])
            ra, dec = self.wcs.pixel_to_world_values(xc+px, yc+py)
            rows.append(dict(ra=float(ra), dec=float(dec), mosaic=f))
        return pd.DataFrame(rows)

    def relative(self, x, y):
        data, east, north = self.samples(x, y)
        init = (0., 0., self.fixed(x, y), np.median(data))
        def error(q):
            dx, dy, flux, bg = q
            return bg + flux*self.beam(east - dx, north - dy) - data
        dx, dy, flux, _ = least_squares(error, init,
            bounds=([-4., -4., -np.inf, -np.inf], [4., 4., np.inf, np.inf])).x
        return dx, dy, flux


def run():
    mosaic = LowMap("mosaic")
    ref = mosaic.sources()
    rows = []
    for name in POINTINGS:
        m = LowMap(name)
        rows.append(m.fluxes())
        pixels = m.wcs.world_to_pixel_values(ref.ra.to_numpy(), ref.dec.to_numpy())
        values = np.array([m.relative(x, y) for x, y in zip(*pixels)])
        ref[name+"_east"], ref[name+"_north"], ref[name+"_peak"] = values.T
        print(name, "reference distances", np.percentile(np.hypot(*values.T[:2]), [50, 90, 100]),
              "flux ratio", np.percentile(values[:, 2]/ref.mosaic, [10, 50, 90]))
    rows.append(mosaic.fluxes())
    results = pd.DataFrame(rows)
    print("References", len(ref))
    print(results.to_string(index=False))
    ref.to_csv(ROOT / "low_field.csv", index=False, float_format="%.10g")
    results.to_csv(ROOT / "low.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    run()
