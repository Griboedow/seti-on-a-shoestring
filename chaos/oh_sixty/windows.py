"""Reproduce the original four-integral receiver on the same scan's unused files."""
import sys

import numpy as np
from scipy import fft
import pandas as pd

from blocks import (ROOT, OLD, SEQ, K, SLOT, LENGTH, FIELDS, grid, rows, raw,
                    pin, check, local, verify_ranges)

SRC = ROOT.parent / "maser_phase_control"
NFFT = 8192
FREQ = np.arange(3990, 4002)[None, :] - np.array([[0], [128]])
TRACKS = ("line", "translated", "HIP9480", "Y_power")
CODE = ["plan.json", "windows.py", "test_lag.py", "run.py",
        "../maser_phase_control/geometry.csv", "../repeat_sky/W3_controls.csv"]
for s in "ABC":
    for field in FIELDS:
        CODE += [f"../maser_phase_control/{s}_{field}.npz",
                 f"../polarization_angle/{s}_{field}_ranges.csv"]


def save(name, table, create=False):
    target = ROOT / (name + ".csv")
    if create and not target.exists():
        table.to_csv(target, index=False, lineterminator="\n", float_format="%.14g")
    pd.testing.assert_frame_equal(pd.read_csv(target), table, check_dtype=False,
                                  check_exact=False, rtol=2e-10, atol=1e-10)
    return table


def old(stage, field, full=False):
    with np.load(SRC / f"{stage}_{field}.npz", allow_pickle=False) as f:
        d = {k: f[k] for k in ("power", "cross", "yy")}
    if full:
        sys.path.insert(0, str(SRC))
        import capture
        sys.path.pop(0)
        ref = capture.reduce(stage, field, offline=True)
        for k, v in d.items():
            np.testing.assert_allclose(v, ref[k], rtol=1e-6, atol=1e-8)
    return d


def reduce(v):
    start, skip, slot = grid(int(v["seq"]))
    data = b"".join(local(v, k, 7).read_bytes() for k in K)
    check(len(data) == LENGTH*len(K), "Unexpected channel byte count")
    stream = memoryview(data)[skip:skip+240*SLOT]
    pieces = []
    for i in range(0, len(stream), 8*SLOT):
        a = raw.decode(stream[i:i+8*SLOT], True).reshape(-1, NFFT, 2)
        pieces.append(fft.fft(a, axis=1, norm="ortho")[:, FREQ, :])
    sky = np.concatenate(pieces).astype(np.complex128)
    check(sky.shape == (240*16, 2, 12, 2), "FFT layout")
    x, y = sky[..., 0], sky[..., 1]
    c = (x*y.conj()).reshape(240, 4, 4, 2, 12).mean(axis=2).mean(axis=1)
    p = (abs(sky)**2).mean(axis=0).transpose(2, 0, 1)
    yy = (abs(y[:, 0])**2).reshape(-1, 4, 12).mean(axis=1).astype("f4")
    return c, p, yy.reshape(-1, 4, 12).mean(axis=1)


def capture(full=False, create=False):
    verify_ranges(raw_data=full or create)
    path = ROOT / "channels.npz"
    if full or create:
        blocks = [reduce(v) for v in rows("files.csv")]
        data = {k: np.stack(q).reshape(len(SEQ), 2, *q[0].shape)
                for k, q in zip(("cross", "power", "yy"), zip(*blocks), strict=True)}
        if create and not path.exists():
            np.savez_compressed(path, **data)
    with np.load(path, allow_pickle=False) as f:
        saved = {k: f[k] for k in f.files}
    if full or create:
        for k, q in data.items():
            np.testing.assert_allclose(saved[k], q, rtol=1e-6, atol=1e-8)
    check(saved["cross"].shape == (9, 2, 240, 2, 12) and
          saved["power"].shape == (9, 2, 2, 2, 12) and
          saved["yy"].shape == (9, 2, 240, 12), "Unexpected data layout")
    check(all(np.isfinite(v).all() for v in saved.values()), "Nonfinite input")
    return saved


def geometry(saved):
    out = []
    for i, seq in enumerate(SEQ):
        start, skip, slot = grid(seq)
        for j, field in enumerate(FIELDS):
            x, y = saved["power"][i, j]
            q = saved["cross"][i, j].mean(axis=0)
            coh = abs(q)/np.sqrt(x*y)
            power = (x + y)[:, 4:8].sum(axis=-1)
            offset = start + skip
            out.append(dict(seq=seq, field=field, sample=offset, skipped=skip,
                            start_s=offset/raw.FS, slot=slot, phase=slot % 60,
                            contrast=power[0]/power[1], min_coherence=coh[0].min(),
                            eligible=bool(power[0] >= 2*power[1] and coh[0].min() >= .30)))
    return pd.DataFrame(out)


def triple(c):
    w = c/np.maximum(abs(c), 1e-24)
    return w[..., :4] * w[..., 8:] * w[..., 4:8].conj()**2


def signs(c, yy, zero):
    z = triple(c) * zero.conj()
    # Separate the two disjoint sets of triples before any signs are taken.
    q = z.reshape(len(c), 3, 2, 2).sum(axis=2)
    s = yy[:, 4:8].reshape(-1, 2, 2).mean(axis=1)
    power = 1j*(s - np.median(s, axis=0))
    return np.concatenate((q, power[:, None, :]), axis=1)


def series(data, full=False):
    original = {}
    for stage in "ABC":
        w, hip = [old(stage, f, full) for f in FIELDS]
        c = np.stack((w["cross"][:,0], w["cross"][:,1], hip["cross"][:,0]), axis=1)
        yy = w["yy"]
        if stage == "A":
            zero = triple(c[:96].mean(axis=0))
            c, yy = c[96:], yy[96:]
        n = len(c)//4
        c = c[:4*n].reshape(n, 4, 3, 12).mean(axis=1)
        yy = yy[:4*n].reshape(n, 4, 12).mean(axis=1)
        original[stage] = signs(c, yy, zero)
    fresh = []
    for j in range(len(SEQ)):
        w, hip = data["cross"][j]
        c = np.stack((w[:,0], w[:,1], hip[:,0]), axis=1)
        fresh.append(signs(c, data["yy"][j,0], zero))
    return original, np.stack(fresh)
