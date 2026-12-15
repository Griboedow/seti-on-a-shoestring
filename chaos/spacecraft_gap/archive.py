"""Range-only Cassini RSR retrieval. Cache originals locally and retain derived averages."""
import hashlib
import json
from pathlib import Path
import struct
import time

import numpy as np

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
BASE = ("https://atmos.nmsu.edu/pdsd/archive/data/co-s-rss-1-sagr1-v10/"
        "cors_0103/sagr1_122/rsr/s10sags2005122_")
FILES = {14:("2111x14x14rd.2a1", 21*3600+11*60+47, 17293, 73671680),
         25:("2140x14x25rd.1a1", 21*3600+40*60+1, 15599, 66452480)}
TIMES = {"pilot":(81000, 16), "early":(81060, 128), "late":(84600, 128)}
SIZE, HEAD, FS = 4260, 260, 1000


def pin(name, names, write=False):
    data = {}
    for key in names:
        b = (HERE/key).read_bytes()
        if key.endswith((".py", ".md", ".csv", ".json")):
            b = b.replace(b"\r\n", b"\n")
        data[key] = hashlib.sha256(b).hexdigest()
    f = HERE/name
    if write and not f.exists():
        f.write_bytes((json.dumps(data, indent=2, sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text()) == data, name


def spec(stage, station):
    first, count = TIMES[stage]
    tail, epoch, rows, size = FILES[station]
    start = (first-epoch)*SIZE
    stop = start+count*SIZE
    assert 0 <= start < stop <= rows*SIZE <= size
    return dict(station=station, url=BASE+tail, total=size, start=start,
                count=stop-start, first_utc_s=first, seconds=count)


def fetch(stage, station, online):
    d = spec(stage, station)
    path = SCR/f"{stage}_{station}.rsr"
    if not path.exists():
        if not online:
            raise FileNotFoundError(path)
        import requests
        SCR.mkdir(exist_ok=True)
        a, b = d["start"], d["start"]+d["count"]-1
        for attempt in range(4):
            time.sleep(.8*(2**attempt))
            try:
                hdr = {"Range":f"bytes={a}-{b}", "Accept-Encoding":"identity"}
                with requests.get(d["url"], headers=hdr, stream=True, timeout=(12, 45)) as response:
                    if response.status_code != 206 or response.headers.get("Content-Range") != f"bytes {a}-{b}/{d['total']}":
                        raise IOError(f"Unexpected response for {path.name}: HTTP {response.status_code}")
                    data = response.content
                    if len(data) != d["count"]:
                        raise IOError("Truncated RSR fragment")
                    path.write_bytes(data)
                    break
            except OSError:
                if attempt == 3:
                    raise
    data = path.read_bytes()
    assert len(data) == d["count"]
    d["sha256"] = hashlib.sha256(data).hexdigest()
    return data, d


def decode(data, stage, station):
    first, count = TIMES[stage]
    assert len(data) == count*SIZE
    modes = set()
    for i in range(count):
        b = data[i*SIZE:i*SIZE+HEAD]
        assert b[:12] == b"NJPL2I00C997" and struct.unpack_from(">I", b, 16)[0] == SIZE-20
        assert struct.unpack_from(">H", b, 40)[0] == first+i-FILES[station][1]
        assert b[43] == station and b[47] == 82 and b[50:52] == b"XX"
        assert b[68:70] == bytes((16, 0)) and struct.unpack_from(">H", b, 70)[0] == 1
        assert struct.unpack_from(">HHd", b, 76) == (2005, 122, float(first+i))
        assert struct.unpack_from(">HH", b, 256) == (10, SIZE-HEAD)
        modes.add((b[52], b[53]))
    # DSN 820-013, 0159-Science, Table 3-2. Convert before doubling to avoid int16 overflow.
    values = np.ndarray((count, FS, 2), dtype=">i2", buffer=data, offset=HEAD,
                        strides=(SIZE, 4, 2)).astype(float)
    q, i = np.moveaxis(2*values+1, -1, 0)
    return i+1j*q, [list(m) for m in sorted(modes)]


def read(stage, online=False):
    z, ledger = [], []
    for station in FILES:
        b, d = fetch(stage, station, online)
        x, modes = decode(b, stage, station)
        d["mode_and_uplink"] = modes
        z.append(x)
        ledger.append(d)
    f = HERE/f"{stage}_ranges.json"
    if online and not f.exists():
        f.write_bytes((json.dumps(ledger, indent=2)+"\n").encode())
    assert json.loads(f.read_text()) == ledger
    return np.stack(z)


def power(x):
    return abs(np.fft.fft(x, axis=-1))**2/FS


def frequency(p):
    return np.rint(np.fft.fftfreq(FS, 1/FS)[p.argmax(axis=-1)]).astype(int)


def tune(p):
    return dict(frequency_hz=frequency(p).tolist(),
                peak_over_median=(p.max(axis=-1)/np.median(p, axis=-1)).tolist())


def mix(x, hz, width):
    assert x.shape[-1] == FS and FS % width == 0
    rot = np.exp(-2j*np.pi*hz[..., None]*np.arange(FS)/FS)
    return (x*rot).reshape(*x.shape[:-1], -1, width).mean(axis=-1).astype("c8")


def reduction(x, ref):
    # All operations are local to a slot. The paid pilots are whole separate seconds.
    fixed = mix(x, ref[:, None], 5)
    guard = mix(x, ref[:, None]+100, 10)
    refresh_power = power(x[:, ::16])
    other = frequency(refresh_power)
    schedule = np.repeat(other, 16, axis=1)
    paid = np.arange(x.shape[1]) % 16 != 0
    refreshed = mix(x[:, paid], schedule[:, paid], 10)
    return dict(fixed5=fixed, guard10=guard, paid10=refreshed, pilots=refresh_power)


def measure(stage, ref=None, online=False):
    x = read(stage, online)
    if stage == "pilot":
        out = dict(initial=power(x).mean(axis=1))
    else:
        out = reduction(x, ref)
    dst = HERE/f"{stage}.npz"
    if online and not dst.exists():
        np.savez_compressed(dst, **out)
    with np.load(dst) as saved:
        assert set(saved.files) == set(out)
        for k, v in out.items():
            np.testing.assert_allclose(saved[k], v, rtol=2e-6, atol=1e-5)
    return out


def load(stage):
    ledger = json.loads((HERE/f"{stage}_ranges.json").read_text())
    for record, station in zip(ledger, FILES, strict=True):
        assert len(record["sha256"]) == 64
        assert all(record[k] == v for k, v in spec(stage, station).items())
    with np.load(HERE/f"{stage}.npz") as saved:
        out = dict(saved)
    shapes = (dict(initial=(2, FS)) if stage == "pilot" else
              dict(fixed5=(2, 128, 200), guard10=(2, 128, 100),
                   paid10=(2, 120, 100), pilots=(2, 8, FS)))
    assert set(shapes) == set(out)
    for k, v in out.items():
        assert v.shape == shapes[k] and np.isfinite(v).all()
    return out
