"""Cross-check a beamformed delay prediction in the archived imaging reduction."""

import json

import numpy as np
import pandas as pd

from inputs import FILES, HERE, load, source
from motion import DURATION, read

FILES_IMG = {
    "UHF-band_ImagingData_MKT.npy": "211726a65e118fbe42c144e06b10b101cf10883d828db4c16bbb2ec5924e4508",
    "S-band_ImagingData_MKT.npy": "e61ca3bf25939c11e440fb37505610447ee95107108bc9a310508e2e609bbcbe",
    "UHF-band_frequency_MKT.npy": "53e029c283bf69fee7150ee9a983b97eb3d4e495ad3613acad85bfa4dd987bb6",
    "S-band_frequency_MKT.npy": "076e7f736b5f3d9b08ee3d73bbddcd38b4b17539d8048911976ecd94b47da00c",
    "Time_MKT.npy": "9ff01aae86bfd130f8cffa70c97de20c7a5443076877e2e2c17f126f8bed24da",
}


def get(name):
    return np.load(
        source(14043008, name, FILES_IMG[name]), mmap_mode="r", allow_pickle=False
    )


def extract(name):
    record = load(name)
    freq = get(name + "-band_frequency_MKT.npy").ravel() / 1e9
    images = get(name + "-band_ImagingData_MKT.npy")
    pilot = images[2000:3600]
    median = np.nanmedian(np.where(pilot != 0, pilot, np.nan), axis=1)
    center = 2000 + np.nanargmax(np.convolve(median, np.ones(60), mode="valid")) + 30
    duration = DURATION[name]
    gate = (FILES[name][0] - 256) * duration / 512
    itimes = (np.arange(len(images)) + 0.5 - center) * 2 + gate
    ptimes = ((np.arange(512) + 0.5) / 512 - 0.5) * duration
    sl = abs(itimes) < duration / 2
    raw = images[sl][:, record["index"]].astype(float)
    itimes = itimes[sl]
    keep = (np.isfinite(raw) & (raw != 0)).all(axis=0) & (np.ptp(raw, axis=0) > 0)
    assert keep.sum() >= 256
    img = raw[:, keep]
    ptuse = read(name, "I")[keep, :, 0].T
    f1 = freq[record["index"][keep]]
    f2 = record["freq"][keep] / 1000
    use = abs(ptimes - gate) <= 400
    a = np.interp(ptimes[use], itimes, np.median(img, axis=1))
    b = np.median(ptuse, axis=1)[use]
    info = {
        "band": name,
        "channels": int(keep.sum()),
        "rows": len(img),
        "center": int(center),
        "profile_corr": np.corrcoef(a, b)[0, 1],
    }
    return info, (itimes, f1, img), (ptimes, f2, ptuse)


def phase(t, freq, offset=0):
    a, b, c = np.array(json.loads((HERE / "trajectory.json").read_text()))
    x = (t[:, None] + offset) / 1000
    return 2 * np.pi * freq * (a + b * x + c * x * x)


def remove(y, freq):
    x = (freq - freq.mean()) / freq.std()
    basis = np.linalg.qr(np.polynomial.polynomial.polyvander(x, 3))[0]
    z = y - (y @ basis) @ basis.T
    return z - z.mean(axis=0)


class Transfer:
    def __init__(self, band, src):
        times, freq, img = src
        outer = abs(times) >= DURATION[band] / 4
        self.t = times[outer]
        self.f = freq
        assert np.all(np.diff(freq) > 0)
        sigma = 1.4826 * np.median(np.abs(img - np.median(img, axis=0)), axis=0)
        assert np.all(sigma > 0)
        self.y = remove(img[outer] / sigma, freq)
        wave = phase(self.t, freq)
        self.demod = np.exp(-1j * wave)
        self.zero = self.measure(self.y)
        self.early = self.t < 0
        self.late = self.t > 0
        self.ref = self.offset_null(self.y)

    def simulate(self, fit, scale, shift):
        w = phase(self.t, self.f, shift)
        return self.y + scale * remove(fit[0] * np.cos(w) + fit[1] * np.sin(w), self.f)

    def estimate(self):
        waves = np.stack(
            [remove(x, self.f).ravel() for x in (self.demod.real, -self.demod.imag)],
            axis=1,
        )
        return np.linalg.lstsq(waves, self.y.ravel(), rcond=None)[0]

    def measure(self, y):
        v = (y * self.demod).mean(axis=1)
        return np.array([v[self.t < 0].mean(), v[self.t > 0].mean()])

    def offset_null(self, y):
        offsets = np.r_[np.arange(-84.5, -4.99, 0.5), np.arange(5, 85, 0.5)]
        offsets = offsets[offsets + 43.69364931 > 5]
        shifted = np.exp(-2j * np.pi * self.f[:, None] * offsets)
        v = y * self.demod
        early = v[self.early].mean(axis=0) @ shifted / len(self.f)
        late = v[self.late].mean(axis=0) @ shifted / len(self.f)
        return np.real(np.conj(early) * late) / abs(early)


def compare(info, img, pulse):
    rows = []
    fit = pulse.estimate()
    for scale, shift in ((0, 0), (1, 0), (5, 0), (1, -60), (1, 60)):
        y = img.simulate(fit, scale, shift)
        x = img.measure(y)
        dot = np.real(x * np.conj(pulse.zero))
        signed = (np.conj(x[0]) * x[1]).real / abs(x[0])
        rank = 1 + (img.ref >= signed).sum()
        ok = (
            info["profile_corr"] >= 0.8
            and signed > 0
            and rank <= 0.01 * (len(img.ref) + 1)
            and np.min(dot) > 0
        )
        rows.append(
            {
                **info,
                "injected": scale,
                "offset_s": shift,
                "early": abs(x[0]),
                "late": abs(x[1]),
                "early_phase": np.angle(x[0], deg=True),
                "late_phase": np.angle(x[1], deg=True),
                "ptuse_early": np.angle(pulse.zero[0], deg=True),
                "ptuse_late": np.angle(pulse.zero[1], deg=True),
                "signed": signed,
                "rank": rank,
                "total": len(img.ref) + 1,
                "pass": ok,
            }
        )
    return rows


if __name__ == "__main__":
    dates = get("Time_MKT.npy")
    print("Time_MKT", len(dates), dates[[0, -1]] / 86400)
    measurements = []
    for band in FILES:
        info, imaging, beam = extract(band)
        print(info, flush=True)
        measurements.extend(
            compare(info, Transfer(band, imaging), Transfer(band, beam))
        )
    data = pd.DataFrame(measurements)
    data.to_csv(HERE / "imaging.csv", index=False, float_format="%.10g")
    print(
        data[
            [
                "band",
                "injected",
                "offset_s",
                "early_phase",
                "late_phase",
                "ptuse_early",
                "ptuse_late",
                "signed",
                "rank",
                "total",
                "pass",
            ]
        ].to_string(index=False)
    )
