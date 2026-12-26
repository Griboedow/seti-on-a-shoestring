"""Separate P091+62 visits in the two undeconvolved IV maps."""
from astropy.coordinates import SkyCoord
from astropy.time import Time
from astropy.io import fits
from astropy.wcs import WCS, FITSFixedWarning
import astropy.units as u
import numpy as np
import pandas as pd
import warnings

from measure import projected, scale, fit
from spectrum import LowMap
from polarization import FILES
from retrieve import ROOT, SCRATCH


class Dirty(LowMap):
    def __init__(self, obs, plane):
        path = SCRATCH / f"L{obs}.fits"
        self.name = f"L{obs}"
        self.bias = 1.
        self.h = h = fits.getheader(path)
        self.mid = Time(h["DATE-OBS"])
        self.ra, self.dec = projected(self.mid)
        self.image = fits.getdata(path).squeeze()[plane]
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            self.wcs = WCS(h).celestial
        self.pix = self.wcs.pixel_scale_matrix*3600
        self.scale = np.sqrt(abs(np.linalg.det(self.pix)))
        self.x, self.y = map(float, self.wcs.world_to_pixel_values(self.ra, self.dec))
        # Undeconvolved images. Nominal resolution supplies a common filter,
        # not a measured point spread function.
        self.maj = self.min = 6.
        self.pa = 0.
        self.dy, self.dx = [m.ravel() for m in np.mgrid[-9:10, -9:10]]


def run():
    refs = pd.read_csv(ROOT / "low_field.csv")
    dx, dy = refs[["P091+62_east", "P091+62_north"]].median().to_numpy()
    pointing = pd.read_csv(ROOT / "pointings.csv").set_index("obs")
    rows, field = [], []
    for obs in FILES:
        for i, stokes in enumerate("IV"):
            m = Dirty(obs, i)
            when = Time(pointing.loc[obs, "mjd"], format="mjd")
            nom = SkyCoord(*projected(when), unit=u.deg)
            pos = nom.spherical_offsets_by(dx*u.arcsec, dy*u.arcsec)
            x, y = m.wcs.world_to_pixel(pos)
            peak = m.fixed(x, y)
            gy, gx = np.mgrid[-10:11, -10:11]*30.
            use = (np.hypot(gx, gy) >= 60) & (np.hypot(gx, gy) <= 300)
            by, bx = y+gy[use]/m.scale, x+gx[use]/m.scale
            data, east, north = m.samples(bx, by)
            beam = m.beam(east, north)
            bg = fit(data, beam)
            noise = scale(bg)
            added = [fit(data + sign*.55*beam, beam)*sign for sign in (-1, 1)]
            oy, ox = np.mgrid[-2:2.01:.25, -2:2.01:.25]
            around = np.hypot(ox, oy) <= 2
            nearby = m.fixed(x+ox[around]/m.scale, y+oy[around]/m.scale)
            pix = m.image[int(round(float(y))), int(round(float(x)))]*1e3
            pix_bg = m.image[np.rint(by).astype(int), np.rint(bx).astype(int)]*1e3
            rows.append(dict(obs=obs, stokes=stokes, peak=peak, noise=noise, snr=peak/noise,
                             nominal=m.fixed(*m.wcs.world_to_pixel(nom)), low=nearby.min(),
                             high=nearby.max(), pixel=pix, pixel_noise=scale(pix_bg),
                             above5=np.sum(np.array(added) >= 5*noise), trials=2*len(bg)))
            for ref in refs.itertuples():
                sx, sy = m.wcs.world_to_pixel(SkyCoord(ref.ra, ref.dec, unit=u.deg))
                px, py = np.linalg.solve(m.pix, [dx, dy])
                val = m.fixed(sx+px, sy+py)
                entry = dict(obs=obs, ra=ref.ra, dec=ref.dec, stokes=stokes,
                             mosaic_I=ref.mosaic, peak=val, ratio=val/ref.mosaic)
                if i == 0:
                    entry["east"], entry["north"], entry["free_flux"] = m.relative(sx, sy)
                field.append(entry)

    for name, result in [("iv", rows), ("iv_field", field)]:
        table = pd.DataFrame(result)
        print(table.round(4).to_string(index=False))
        table.to_csv(ROOT / f"{name}.csv", index=False, float_format="%.11g")


if __name__ == "__main__":
    run()
