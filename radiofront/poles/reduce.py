"""Read only numeric array literals from the checksum-pinned astronomy archives."""

import json
import pickletools
import sys
from pathlib import Path

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent))
from fetch import source

DATES = ["feb", "mar", "apr"]
CELLS = 10 * (np.arange(52) - 25.5)


def literals(file):
    # No object construction or executable instructions from the pickle streams.
    with file.open("rb") as stream:
        return [
            v if isinstance(v, bytes) else v.encode("latin1")
            for op, v, _ in pickletools.genops(stream)
            if op.name in ("BINBYTES", "BINUNICODE") and len(v) > 100
        ]


def askap(file):
    _, fr, ts, _, _, ds = literals(file)
    freq = np.frombuffer(fr, "<f8")
    time = np.frombuffer(ts, "<f8")
    x = np.frombuffer(ds, "<c8").reshape(len(time), len(freq), 4)
    return time, freq, (x[..., 0].real + x[..., 3].real) / 2


def atca(files):
    time = np.frombuffer(literals(files["times"])[0], "<f8")
    freq = np.frombuffer(literals(files["freqs"])[0], "<f8")
    raw, mask = literals(files["stokes_I"])
    keep = ~np.frombuffer(mask, dtype=bool)
    intensity = np.where(keep, np.frombuffer(raw, "<c8").real, np.nan)
    return time, freq, intensity.reshape(len(time), len(freq))


def extract(data, epoch):
    times, freq, values = data
    assert np.all(np.diff(times) > 0)
    target = epoch * 86400 + CELLS
    index = np.abs(target[:, None] - times).argmin(axis=1)
    delta = times[index] - target
    result = []
    for band in [freq < np.median(freq), freq >= np.median(freq)]:
        flux = values[index][:, band].astype(float)
        valid = np.isfinite(flux) & (flux != 0)
        use = (abs(delta) <= 5.1) & (valid.mean(axis=1) >= 0.25)
        y = np.full(len(target), np.nan)
        y[use] = np.nanmedian(np.where(valid[use], flux[use], np.nan), axis=1)
        result.append(y)
    return np.stack(result)


def build():
    files = {
        name: source(14043008, name, digest)
        for name, digest in json.loads((HERE / "inputs.json").read_text()).items()
    }
    times = files["J1839_ToA.tim"].read_text().splitlines()
    profiles = []
    for tag in DATES:
        if tag in ("feb", "mar"):
            sb, key = ("58753", "epoch4") if tag == "feb" else ("60091", "epoch7")
            data = askap(files[f"SB{sb}_J1839-07_askap.pkl"])
        else:
            key = "atca20240429"
            data = atca(
                {
                    v: files[f"20240429_{v}_J1839-07_ATCA.pkl"]
                    for v in ("times", "freqs", "stokes_I")
                }
            )
        epochs = [float(s.split()[2]) for s in times if key in s][:2]
        assert len(epochs) == 2 and 11000 < (epochs[1] - epochs[0]) * 86400 < 12200
        out = np.stack(
            [[extract(data, t + shift / 86400) for t in epochs] for shift in (0, 1200)]
        )
        print(tag, "finite signal and control cells", np.isfinite(out).sum(axis=-1))
        profiles.append(out)
    np.savez_compressed(HERE / "profiles.npz", profiles=np.stack(profiles))


if __name__ == "__main__":
    build()
