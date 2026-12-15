"""Reduce NICER cleaned photons to full spins in contiguous local clock fits."""
import sys
import hashlib
import numpy as np
import pandas as pd
from scipy.signal import zoom_fft
from astropy.io import fits
from archive import HERE, SCR, selected, save

P0 = {"Her_X-1": 1.2377, "Cen_X-3": 4.794}
NPH = 16


def clock(t, duration, nominal):
    # Evaluate a four-harmonic periodogram on a fine uniform time histogram.
    dt = nominal / 128
    f = (1 + np.linspace(-.003, .003, 121)) / nominal
    counts = np.bincount((t / dt).astype(int), minlength=int(np.ceil(duration / dt)))
    power = sum(abs(zoom_fft(counts, h * f[[0, -1]], len(f), fs=1 / dt, endpoint=True))**2
                for h in range(1, 5))
    k = power.argmax()
    p = 1 / f[k]
    # Choose the brightest quarter of a spin on the integrated profile.
    coarse = np.bincount(np.floor(t / p * 64).astype(int) % 64, minlength=64)
    first = np.convolve(np.r_[coarse, coarse[:15]], np.ones(16), "valid").argmax()
    # Gate falls at phase 0.125 to 0.375. Its centre is 0.25.
    return p, int(k), ((first - 8) % 64) / 64


def reduce_block(t, parity, start, stop, nominal):
    p, k, shift = clock(t-start, stop-start, nominal)
    cycles = int((stop-start) / p - shift)
    spin_phase = np.floor(((t-start) / p - shift) * NPH).astype(int)
    ok = (spin_phase >= 0) & (spin_phase < cycles * NPH)
    indices = spin_phase[ok] * 2 + parity[ok]
    hist = np.bincount(indices, minlength=cycles * NPH * 2).reshape(cycles, NPH, 2).transpose(0, 2, 1)
    profile = hist.sum(axis=0)
    n = profile.sum(axis=1)
    z = 2 * (abs(np.fft.rfft(profile, axis=1)[:, 1:5])**2).sum(axis=1) / np.maximum(n, 1)
    peak = profile[:, 2:6].sum(axis=1) / np.maximum(n, 1)
    ok_clock = 0 < k < 120 and min(z) >= 50 and min(peak) > .25
    assert hist.max() < 65535
    info = dict(start=start, stop=stop, period=p, frequency_index=k, phase_shift=shift,
                spins=cycles, counts=int(n.sum()), z_even=z[0], z_odd=z[1],
                peak_even=peak[0], peak_odd=peak[1], usable=int(ok_clock))
    return info, hist.astype(np.uint16)


def extract(row, digest):
    f = SCR/(str(row.obsid)+".evt.gz")
    assert hashlib.sha256(f.read_bytes()).hexdigest() == digest
    with fits.open(f, memmap=False) as ff:
        events, gti = ff["EVENTS"], ff["GTI"]
        assert events.header["OBJECT"] == row.name
        assert events.header["TIMESYS"] == "TT" and events.header["TIMEUNIT"] == "s"
        pi = events.data["PI"]
        mask = (pi >= 100) & (pi < 1000)
        t = events.data["TIME"][mask] + events.header.get("TIMEZERO", 0)
        parity = events.data["DET_ID"][mask].astype(int) % 2
        intervals = np.column_stack((gti.data["START"], gti.data["STOP"])) + gti.header.get("TIMEZERO", 0)
    assert np.all(np.diff(t) >= 0) and np.all(intervals[1:, 0] >= intervals[:-1, 1])
    p = P0[row.name]
    for g, (a, b) in enumerate(intervals):
        if b-a < 36*p:
            continue
        limits = np.linspace(a, b, int(np.ceil((b-a)/(160*p)))+1)
        for start, stop in zip(limits[:-1], limits[1:]):
            lo, hi = np.searchsorted(t, (start, stop))
            info, counts = reduce_block(t[lo:hi], parity[lo:hi], start, stop, p)
            yield dict(name=row.name, obsid=row.obsid, gti=g, **info), counts


def fold(stage, check=False):
    sample = selected(stage)
    manifest = pd.read_csv(HERE/(stage+"_manifest.csv")).set_index("obsid")
    meta, spins = [], []
    offset = 0
    for row in sample.itertuples():
        for info, counts in extract(row, manifest.loc[row.obsid, "sha256"]):
            meta.append(dict(offset=offset, **info))
            spins.append(counts)
            offset += len(counts)
    blocks = pd.DataFrame(meta)
    file = HERE/(stage+"_pulses.npz")
    if check:
        assert file.exists() and (HERE/(stage+"_blocks.csv")).exists()
    save(stage+"_blocks", blocks)
    all_spins = np.concatenate(spins)
    if not file.exists():
        np.savez_compressed(file, pulses=all_spins)
    np.testing.assert_array_equal(np.load(file)["pulses"], all_spins)
    print(blocks.groupby(["name", "obsid", "usable"])[["spins", "counts"]].sum())


if __name__ == "__main__":
    for arg in sys.argv[1:]:
        fold(arg)


