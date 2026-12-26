"""Fit the restoring beam at a moving position in the VLASS maps."""
import warnings

from astropy.coordinates import get_body_barycentric, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.wcs import WCS, FITSFixedWarning
import astropy.units as u
import numpy as np
import pandas as pd
from scipy.ndimage import maximum_filter
from scipy.optimize import least_squares

from retrieve import ROOT, SCRATCH, IMAGES

STAR = pd.read_csv(ROOT.parents[1] / "magnetic/sample.csv").set_index("name").loc["LHS 1817"]
RAD = np.pi/180.
LOC = SkyCoord(STAR.ra*u.deg, STAR.dec*u.deg)


def scale(y):
    return 1.4826*np.nanmedian(np.abs(y - np.nanmedian(y)))


def projected(time):
    """Gaia J2016.0 with linear proper motion and geocentric annual parallax."""
    ra, dec = RAD*np.array([STAR.ra, STAR.dec])
    east = np.array([-np.sin(ra), np.cos(ra), 0])
    north = np.cross(LOC.cartesian.xyz.value, east)
    earth = get_body_barycentric("earth", time).xyz.to_value(u.au)
    dt = time.tdb.jyear - 2016.
    dra = (dt*STAR.pmra - STAR.parallax*(earth @ east))/3.6e6/np.cos(dec)
    ddec = (dt*STAR.pmdec - STAR.parallax*(earth @ north))/3.6e6
    return STAR.ra + dra, STAR.dec + ddec


class Map:
    def __init__(self, name):
        self.name = name
        self.bias = .85 if name == "ql1" else (.92 if name.startswith("ql") else 1.)
        self.h = h = fits.getheader(SCRATCH / f"{name}.fits")
        assert h["BUNIT"].strip().lower() == "jy/beam"
        self.t0 = Time(h["DATE-OBS"])
        self.t1 = Time(58064.348344907405, format="mjd") if name == "ql1" else Time(h["DATE-END"])
        self.mid = self.t0 + .5*(self.t1 - self.t0)
        self.ra, self.dec = projected(self.mid)
        self.image = fits.getdata(SCRATCH / f"{name}.fits", memmap=True).squeeze()
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", FITSFixedWarning)
            self.wcs = WCS(h).celestial
        self.pix = self.wcs.pixel_scale_matrix*3600
        self.scale = np.sqrt(abs(np.linalg.det(self.pix)))
        self.x, self.y = map(float, self.wcs.world_to_pixel_values(self.ra, self.dec))
        self.maj, self.min = h["BMAJ"]*3600, h["BMIN"]*3600
        self.pa = h["BPA"]*RAD
        r = int(np.ceil(6/self.scale))
        self.dy, self.dx = [m.ravel() for m in np.mgrid[-r:r+1, -r:r+1]]

    def beam(self, east, north):
        co, si = np.cos(self.pa), np.sin(self.pa)
        u = (east*si + north*co)/self.maj
        v = (east*co - north*si)/self.min
        return np.exp(-4*np.log(2)*(u**2 + v**2))

    def samples(self, x, y):
        dx = np.rint(x).astype(int)[..., None] + self.dx
        dy = np.rint(y).astype(int)[..., None] + self.dy
        data = np.asarray(self.image[dy, dx], float)*(1000/self.bias)
        sx = dx - np.asarray(x)[..., None]
        sy = dy - np.asarray(y)[..., None]
        return data, self.pix[0, 0]*sx + self.pix[0, 1]*sy, self.pix[1, 0]*sx + self.pix[1, 1]*sy

    def fixed(self, x, y):
        data, east, north = self.samples(x, y)
        return fit(data, self.beam(east, north))

    def free(self, x, y):
        data, east, north = self.samples(x, y)
        b = self.beam(east, north)
        init = (0., 0., fit(data, b), np.median(data))
        def error(q):
            dx, dy, flux, bg = q
            return bg + flux*self.beam(east - dx, north - dy) - data
        dx, dy, flux, _ = least_squares(error, init,
            bounds=([-1.5, -1.5, -np.inf, -np.inf], [1.5, 1.5, np.inf, np.inf])).x
        return dx, dy, flux

    def stats(self):
        gy, gx = np.mgrid[-15:16, -15:16]*12.
        use = (np.hypot(gx, gy) >= 24) & (np.hypot(gx, gy) <= 180)
        x, y = self.x + gx[use]/self.scale, self.y + gy[use]/self.scale
        data, east, north = self.samples(x, y)
        beam = self.beam(east, north)
        bg = fit(data, beam)
        noise = scale(bg)
        peak = self.fixed(self.x, self.y)
        out = dict(map=self.name, start_utc=self.t0.isot, end_utc=self.t1.isot,
                   ra=self.ra, dec=self.dec, major=self.maj, minor=self.min,
                   bias=self.bias, peak=peak, noise=noise, blanks=np.sum(np.isfinite(bg)),
                   blank_median=np.nanmedian(bg), snr=peak/noise)
        if peak > 5*noise:
            out["east"], out["north"], out["free_peak"] = self.free(self.x, self.y)
        # One artificial 1 mJy unresolved source at each background location.
        # Subtract the same location without the source to isolate attenuation.
        ang = np.linspace(0, 2*np.pi, len(x), endpoint=False)
        for radius in (0., .25, .50):
            added = self.beam(east-radius*np.sin(ang)[:, None], north-radius*np.cos(ang)[:, None])
            got = fit(data + added, beam)
            label = f"{int(100*radius):02d}"
            out["gain"+label] = np.nanmedian(got-bg)
            out["pass"+label] = np.sum(got >= 5*noise)
            out["min_gain"+label] = np.nanmin(got-bg)
        return out

    def references(self):
        """Bright non-edge maxima in the first image, excluding the moving target."""
        assert self.name == "ql1"
        a = self.image
        y, x = np.where((a == maximum_filter(a, size=25)) & (a > .004))
        edge = np.minimum.reduce([x, y, a.shape[0]-1-y, a.shape[1]-1-x])
        keep = (edge > 120) & (np.hypot(x-self.x, y-self.y) > 60)
        rows = []
        for xc, yc in zip(x[keep], y[keep]):
            dx, dy, flux = self.free(xc, yc)
            px, py = np.linalg.solve(self.pix, [dx, dy])
            ra, dec = self.wcs.pixel_to_world_values(xc+px, yc+py)
            rows.append(dict(ra=float(ra), dec=float(dec), ql1=flux))
        return pd.DataFrame(rows)


def fit(data, beam):
    # Project out a constant sky. The fitted beam height is in mJy.
    shape = beam - beam.mean(axis=-1, keepdims=True)
    return (shape*data).sum(axis=-1)/(shape*shape).sum(axis=-1)


def run():
    measurements = []
    for name, _ in IMAGES:
        m = Map(name)
        row = m.stats()
        print(name, row)
        measurements.append(row)
        if name == "ql1":
            refs = m.references()
        else:
            x, y = m.wcs.world_to_pixel_values(refs.ra.to_numpy(), refs.dec.to_numpy())
            refs[name] = m.fixed(x, y)
        del m
    pd.DataFrame(measurements).to_csv(ROOT / "peaks.csv", index=False, float_format="%.12g")
    refs.to_csv(ROOT / "field.csv", index=False, float_format="%.12g")
    print("References", len(refs))
    print(refs.iloc[:, 2:].div(refs.ql1, axis=0).describe())


if __name__ == "__main__":
    run()
