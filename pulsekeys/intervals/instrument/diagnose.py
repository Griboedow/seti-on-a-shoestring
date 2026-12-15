"""Reconstruct the extra pulse train in J1643-4505 and compare it to J1644-4559."""

import hashlib
import io
import json

import numpy as np
from astropy import units as u
from astropy.constants import c
from astropy.coordinates import EarthLocation, SkyCoord
from astropy.io import fits
from astropy.time import Time
from astropy.utils import iers
from comparison import CACHE, HERE, NEIGHBOR, OTHER, TARGET, decode, rows
from scipy.ndimage import uniform_filter1d

from pulsekeys.deep.data.census import _members

NBIN = 256
iers.conf.auto_download = False


def read(name, table, directory):
    row = next(r for r in rows(table) if r["name"] == name)
    raw = (directory / (name + ".segment")).read_bytes()
    if hashlib.sha256(raw).hexdigest() != row["sha256"]:
        raise ValueError(f"{name} raw SHA-256 mismatch")
    x, windows, _ = decode(row, raw)
    centers, weight = [], []
    for path, data in _members(io.BytesIO(raw), len(raw)):
        if path.endswith("pipeline_info.json"):
            metadata = json.loads(data)
        if not path.endswith(".spCF"):
            continue
        with fits.open(io.BytesIO(data), memmap=False) as ff:
            h, sub = ff[0].header, ff["SUBINT"].data
            centers.extend(
                h["STT_IMJD"] * 86400.0
                + h["STT_SMJD"]
                + h["STT_OFFS"]
                + sub["OFFS_SUB"]
            )
            weight.extend(sub["DAT_WTS"].ravel())
    if not np.all(np.diff(centers) > 0):
        raise ValueError("Unexpected storage order")
    sky = SkyCoord(h["RA"], h["DEC"], unit=(u.hourangle, u.deg))
    mid = Time(np.mean(centers) / 86400, format="mjd", scale="utc")
    relative = np.asarray(centers) - centers[0]
    p, zero = np.polyfit(np.arange(len(centers)), relative, 1)
    mask = np.zeros(1024, dtype=bool)
    for left, right in np.ceil(np.asarray(windows["off"]) * 1024).astype(int):
        mask[np.arange(left, right if right >= left else right + 1024) % 1024] = True
    details = {
        "name": name,
        "utc": row["utc"],
        "mid_utc": mid.isot,
        "n": len(x),
        "ra": h["RA"],
        "dec": h["DEC"],
        "dm": metadata["psr"]["info"]["dm"],
        "period_s": p,
        "max_timing_residual_us": 1e6
        * max(abs(relative - zero - np.arange(len(centers)) * p)),
        "weight_min": float(min(weight)),
        "weight_max": float(max(weight)),
        "excised_channel_count": len(metadata["zap_chans"]),
        "snr": metadata["snr"],
        "snr_per_pulse": metadata["snr_per_pulse"],
        "pipeline": metadata["version"],
        "off_bins": int(mask.sum()),
    }
    return x.astype(float), mask, relative, sky, mid, details


def spectrum(x, mask, p):
    """Use apparent spin spacing to unwrap phases. Remove the target and slow baseline."""
    z = x - x.mean(axis=0)
    z -= uniform_filter1d(z[:, mask].mean(axis=1), size=33)[:, None]
    n = len(z)
    v = (
        abs(np.fft.rfft((z * mask).ravel(), n=z.size * 8))
        * 2
        / (n * sum(mask) * z[:, mask].std())
    )
    df = 1 / (n * p * 8)

    def local(f, window=0.012):
        lo = int((f - window) / df)
        hi = int((f + window) / df) + 1
        j = lo + np.argmax(v[lo:hi])
        a, b, d = v[j - 1 : j + 2] ** 2
        offset = 0.5 * (a - d) / (a - 2 * b + d)
        return (j + offset) * df, v[j]

    # The strongest non-slow peak in the full observation is the extra fundamental.
    start = int(0.5 / df) + 1
    strongest = (start + np.argmax(v[start:])) * df
    hs = np.arange(1, 33)
    fi, amp = np.array([local(k / 0.455060) for k in hs]).T
    f0 = np.average(fi / hs, weights=(hs * amp) ** 2)
    mains = [local(i * 50, 0.025) for i in range(1, 5)]
    return (
        z,
        {
            "frequency_hz": f0,
            "period_s": 1 / f0,
            "strongest_hz": strongest,
            "resolution_hz": 1 / (n * p),
            "mains_50hz_peaks": mains,
        },
        np.column_stack((hs, fi, amp, ((fi * p + 0.5) % 1 - 0.5))),
    )


def phase_indices(dt, p, f, bins):
    # Constant phase origin is arbitrary. Each PSRFITS SUBINT is one rotation.
    time = dt[:, None] + np.arange(1024)[None, :] * (p / 1024)
    return (((time * f) % 1) * bins).astype(int)


def fold(z, ix, bins):
    count = np.bincount(ix.ravel(), minlength=bins)
    if not count.all():
        raise ValueError("Empty fold bin")
    return np.bincount(ix.ravel(), weights=z.ravel(), minlength=bins) / count


def lag(a, b):
    # Roll the separate November profile so it lines up with the May train.
    return int(np.argmax(np.fft.ifft(np.fft.fft(a) * np.conj(np.fft.fft(b))).real))


def corr(a, b):
    return float(np.corrcoef(a, b)[0, 1])


def unit(a):
    return (a - a.min()) / np.ptp(a)


def timing(mid, sky, p, q):
    """Approximate first-order period transformation. No pulse connection between epochs."""
    site = EarthLocation.from_geocentric(5109360.0, 2006852.5, -3238948.0, unit=u.m)
    v = sky.radial_velocity_correction(obstime=Time(mid), location=site)
    pc = np.array([p, q]) * (1 + (v / c).to_value(u.one))
    return {
        "correction_m_s": v.to_value(u.m / u.s).tolist(),
        "corrected_periods_s": pc.tolist(),
        "raw_delta_ppm": 1e6 * (q / p - 1),
        "corrected_delta_ppm": 1e6 * (pc[1] / pc[0] - 1),
    }


def main():
    x, off, dt, target, may, first = read(
        TARGET, HERE.parent / "data" / "catalog.csv", CACHE
    )
    compare, _, _, neighbor, nov, second = read(
        NEIGHBOR, HERE / "comparison.csv", OTHER
    )
    p = first["period_s"]
    z, fit, harmonics = spectrum(x, off, p)
    f = fit["frequency_hz"]
    split = len(x) // 2
    halves = [spectrum(a, off, p)[1]["frequency_hz"] for a in np.array_split(x, 2)]
    fit["half_frequencies_hz"] = halves
    fit["half_periods_s"] = [1 / a for a in halves]
    ix = phase_indices(dt, p, f, NBIN)
    folded = fold(z[:, off], ix[:, off], NBIN)
    ref = compare.mean(0).reshape(NBIN, -1).mean(1)
    shift = lag(folded, ref)
    ref = np.roll(ref, shift)
    first_half = fold(z[:split, off], ix[:split, off], NBIN)
    second_half = fold(z[split:, off], ix[split:, off], NBIN)
    native = fold(z[:, off], phase_indices(dt, p, f, 1024)[:, off], 1024)
    full_ref = compare.mean(0)
    metrics = {
        "phase_bins": NBIN,
        "neighbor_shift_bins": shift,
        "correlation": corr(folded, ref),
        "half_correlations_fixed_shift": [
            corr(a, ref) for a in (first_half, second_half)
        ],
        "native_1024bin_correlation": corr(
            native, np.roll(full_ref, lag(native, full_ref))
        ),
    }
    # Repeat the alignment using only the first half's harmonic fit and lag.
    first_ix = phase_indices(dt, p, halves[0], NBIN)
    train = fold(z[:split, off], first_ix[:split, off], NBIN)
    valid = fold(z[split:, off], first_ix[split:, off], NBIN)
    metrics["second_half_first_half_clock_and_lag_r"] = corr(
        valid, np.roll(ref, lag(train, ref))
    )
    # On opposite sides of the fitted period, compare identical phase widths.
    small = phase_indices(dt, p, f, 128)
    peak = int(fold(z[:split, off], small[:split, off], 128).argmax())
    hit = abs((small - peak + 64) % 128 - 64) <= 1
    opposite = abs((small - peak) % 128 - 64) <= 1
    sigma = np.std(z[:, off])
    sectors = []
    sector_curves = []
    for i in range(16):
        block = np.s_[split:, i * 64 : (i + 1) * 64]
        value = z[block]
        high = value[hit[block]]
        low = value[opposite[block]]
        sectors.append(
            [
                i * 64,
                (i + 1) * 64,
                len(high),
                len(low),
                (high.mean() - low.mean()) / sigma,
            ]
        )
        sector_curves.append(fold(value, small[block], 128) / sigma)
    summary = {
        "target": first,
        "comparison": second,
        "separation_deg": target.separation(neighbor).deg,
        "comb": fit,
        "profile": metrics,
        "timing": timing([may, nov], neighbor, fit["period_s"], second["period_s"]),
        "peak_bin_of_128": peak,
        "second_half_sector_min_sigma": min(t[-1] for t in sectors),
        "second_half_sector_max_sigma": max(t[-1] for t in sectors),
    }
    (HERE / "diagnostic.json").write_bytes(
        (json.dumps(summary, indent=2, allow_nan=False) + "\n").encode()
    )
    save(
        "harmonics.csv",
        "harmonic,peak_hz,amplitude_in_off_bin_sd,alias_cycles_per_target_rotation",
        harmonics,
    )
    save(
        "profile.csv",
        "bin,may_off,november_aligned,may_first,may_second",
        np.column_stack(
            (
                np.arange(NBIN),
                unit(folded),
                unit(ref),
                unit(first_half),
                unit(second_half),
            )
        ),
    )
    save(
        "sectors.csv",
        "start,stop,peak_samples,opposite_samples,difference_in_off_bin_sd",
        sectors,
    )
    save(
        "map.csv",
        "extra_phase_bin," + ",".join(f"sector_{i}" for i in range(16)),
        np.column_stack((np.arange(128), np.array(sector_curves).T)),
    )
    print(json.dumps(summary, indent=2))


def save(file, header, x):
    np.savetxt(HERE / file, x, delimiter=",", comments="", header=header, fmt="%.11g")


if __name__ == "__main__":
    main()
