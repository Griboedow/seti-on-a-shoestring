"""Polarization sign test on two short samples from the ATA 6EQUJ5 archive.

Run with Python 3 and NumPy: python polarization_test.py
Add --repeat to run the 48 paired trials (about a minute).
Downloads only the first 12.61 MB of each file if the original prefixes
are unavailable locally. No installation or permanent downloads needed.
Data: https://seti.berkeley.edu/wow/overview.html
This is a receiver-side injection experiment, not a survey or a p-value.
"""
import hashlib
from pathlib import Path
from urllib.request import Request, urlopen

import numpy as np

STEM = "guppi_59720_38457_170615905_6EQUJ5_0001"
BASE = "https://bldata.berkeley.edu/6EQUJ5/6EQUJ5_ATA/" + STEM + "/seti-node6.0/"
SIZE = 12606976
SHA256 = (
    "5e50a45830f91d17e7b7f8152d13fd284ae10c9c2978f56848cdef6a243efe60",
    "5323a1fdc93c218efbc9cec852b6452eda4baad207fabefcf0595a206827043c",
)
NCHAN, NSAMP, HEADER = 192, 8192, 7680
LENGTH = 64  # voltage samples per polarization state, each 2 microseconds
OFFSET = 2   # synthetic packet starts at the third polarization state
RATIOS = (0.10, 0.25, 0.50)


def raw_voltages(beam):
    path = Path(__file__).with_name("beam%d.raw" % beam)
    if path.exists():
        with path.open("rb") as f:
            data = f.read(SIZE)
    else:
        url = BASE + STEM + "-beam%04d.0000.raw" % beam
        req = Request(url, headers={"Range": "bytes=0-%d" % (SIZE-1)})
        with urlopen(req, timeout=60) as f:
            data = f.read(SIZE)
    if hashlib.sha256(data).hexdigest() != SHA256[beam]:
        raise ValueError("Unexpected archive bytes for beam %d" % beam)
    # First GUPPI block only: channel, time, polarization, real/imag.
    # CF16 (two little-endian half floats per complex sample).
    n = NCHAN * NSAMP * 4
    a = np.frombuffer(data, dtype="<f2", count=n, offset=HEADER)
    assert data[HEADER + 2*n:].startswith(b"BACKEND =")
    a = a.astype(np.float64).view(np.complex128).reshape(NCHAN, NSAMP, 2)
    assert np.isfinite(a).all()
    # Scale both polarizations by the same real gain within each channel.
    return a / np.sqrt((np.abs(a)**2).sum(-1).mean(1)[:, None, None])


def stokes(z):
    x, y = z[..., 0], z[..., 1]
    c = 2*x*y.conjugate()
    return np.stack((np.abs(x)**2 - np.abs(y)**2, c.real, c.imag), axis=-1)


def signs(p):
    # Input has shape (..., 3 times, 3 Stokes components).
    return np.sign(np.einsum("...i,...i->...", np.cross(p[..., 0, :], p[..., 1, :]),
                             p[..., 2, :]))


def test(p):
    result = []
    for phase in range(6):
        count = (p.shape[1] - phase)//6
        block = p[:, phase:phase+6*count].reshape(len(p), count, 2, 3, 3)
        s = signs(block)
        product = s[..., 0] * s[..., 1]
        result.append((np.count_nonzero(product > 0), np.count_nonzero(product)))
    return np.array(result)


def directions(rng, nslots, offset=OFFSET):
    # An isotropic distribution of pure polarizations on the Poincare sphere.
    j = rng.normal(size=(NCHAN, nslots, 4)).view(np.complex128)
    j /= np.linalg.norm(j, axis=-1, keepdims=True)
    coded = j.copy()
    n = (nslots-offset)//6
    packets = coded[:, offset:offset+6*n].reshape(NCHAN, n, 2, 3, 2)
    assert np.shares_memory(packets, coded)
    bits = rng.choice([-1, 1], size=(NCHAN, n, 1))
    flip = signs(stokes(packets)) != bits
    # Replace the third polarization with its orthogonal state if needed.
    # This negates Q,U,V without changing intensity.
    third = packets[..., 2, :]
    third[flip] = third[flip][:, ::-1].conj() * [-1, 1]
    assert np.all(signs(stokes(packets)) == bits)
    assert np.allclose((np.abs(j)**2).sum(-1), (np.abs(coded)**2).sum(-1))
    return j, coded


def integrate(z, length):
    return stokes(z).reshape(len(z), -1, length, 3).mean(axis=2)


def show(label, p):
    pairs = test(p)
    rates = 100.0*pairs[:, 0]/pairs[:, 1]
    print("%-22s" % label, " ".join("%7.3f" % r for r in rates),
          "    %d/%d at offset %d" % (*pairs[OFFSET], OFFSET))
    return rates



def repeat_experiment(a, runs=48):
    """Repeat with fresh data bits, polarizations and envelopes on the same recorded background.

    Randomize the hidden offset over all six alternatives, balanced by design.
    Only the code and control know the offset. The detector must pick it from
    the first 96 channels. It then measures agreement on the other 96.
    """
    rng = np.random.RandomState(643125)
    assert runs % 6 == 0
    offsets = rng.permutation(np.tile(np.arange(6), runs//6))
    result = np.empty((runs, 2, 3))
    nslots = NSAMP//LENGTH
    for run, offset in enumerate(offsets):
        both = directions(rng, nslots, offset)
        # One envelope for the paired code and control in this trial.
        amp = np.sqrt(rng.chisquare(4, size=(NCHAN, NSAMP))/4)
        env = amp * np.exp(2j*np.pi*rng.random_sample(amp.shape))
        env /= np.sqrt((np.abs(env)**2).mean(1, keepdims=True))
        for idx, pol in enumerate(both):
            p = np.empty((NCHAN, nslots, 3))
            for start in range(0, NCHAN, 16):
                group = slice(start, start+16)
                signal = env[group, :, None]*np.repeat(pol[group], LENGTH, axis=1)
                p[group] = integrate(a[group] + 0.5*signal, LENGTH)
            fit, check = test(p[:NCHAN//2]), test(p[NCHAN//2:])
            picked = np.argmax(fit[:, 0]/fit[:, 1])
            rate = check[:, 0]/check[:, 1]
            result[run, idx] = (picked == offset, rate[picked], rate[offset])
    print("Repeated trials with injected power 0.25 of the original power")
    for idx, label in enumerate(("control", "code")):
        correct, held, oracle = result[:, idx].T
        print("%s: alignment found %d/%d, mean held-out match %.3f%%, SD %.3f pp, known offset %.3f%%" %
              (label, correct.sum(), runs, held.mean()*100, held.std(ddof=1)*100, oracle.mean()*100))

def main():
    rng = np.random.RandomState(20260521)
    nslots = NSAMP//LENGTH
    uncoded, coded = directions(rng, nslots)
    print("Match percent by offset       0       1       2       3       4       5")
    show("pure code", stokes(coded))
    show("pure control", stokes(uncoded))
    a = raw_voltages(0)
    show("archive beam 0", integrate(a, LENGTH))
    show("archive beam 1", integrate(raw_voltages(1), LENGTH))
    # A random complex envelope with the same instantaneous intensity law
    # as two independent complex Gaussian feeds. Its polarization direction
    # is fixed for LENGTH samples. Coded and control have identical envelopes.
    envelope = np.sqrt(rng.chisquare(4, size=(NCHAN, NSAMP))/4)
    envelope = envelope * np.exp(2j*np.pi*rng.random_sample(envelope.shape))
    envelope /= np.sqrt((np.abs(envelope)**2).mean(1, keepdims=True))
    for ratio in RATIOS:
        for name, pol in (("control", uncoded), ("code", coded)):
            p = np.empty((NCHAN, nslots, 3))
            for start in range(0, NCHAN, 16):
                group = slice(start, start+16)
                signal = envelope[group, :, None]*np.repeat(pol[group], LENGTH, axis=1)
                observed = a[group] + np.sqrt(ratio)*signal
                p[group] = integrate(observed, LENGTH)
            show("beam 0 + %s %.2f" % (name, ratio), p)
            # Select alignment in first half only, score it in second half.
            fit, check = test(p[:NCHAN//2]), test(p[NCHAN//2:])
            picked = np.argmax(fit[:, 0]/fit[:, 1])
            print("  First 96 channels chose %d. Last 96 channels: %.3f%%" %
                  (picked, 100*check[picked, 0]/check[picked, 1]))


if __name__ == "__main__":
    main()
    import sys
    if '--repeat' in sys.argv:
        repeat_experiment(raw_voltages(0))

