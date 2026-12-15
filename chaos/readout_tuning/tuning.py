"""Select carriers using only experimental Fig. 2 and Fig. 3 response columns."""
import argparse
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen
import zipfile


HERE = Path(__file__).resolve().parent
ZIP = HERE / "scratch" / "data_repository.zip"
URL = "https://zenodo.org/records/17150504/files/data_repository.zip?download=1"
SHA = "b885ea31e8f5d9f70b274aa999f06e0e5a0fc156f846ee2e96e57776d69e2c96"
RATES = {"0.5": ("0p5", 2), "1": ("1", 3)}
POWERS = (-31, -28, -25, -22)
CENTERS = range(548, 575)
GRID = range(547, 576)


def hashes(name):
    for path, want in json.loads((HERE / name).read_bytes()).items():
        src = (HERE / path).read_bytes().replace(b"\r\n", b"\n")
        if hashlib.sha256(src).hexdigest() != want:
            raise ValueError(f"{path} differs from {name}")


def archive(fetch=False):
    if not ZIP.exists() and fetch:
        with urlopen(URL, timeout=60) as response:
            data = response.read()
    else:
        data = ZIP.read_bytes()
    if hashlib.sha256(data).hexdigest() != SHA:
        raise ValueError("Unexpected data archive")
    if not ZIP.exists():
        ZIP.parent.mkdir(exist_ok=True)
        ZIP.write_bytes(data)
    return zipfile.ZipFile(io.BytesIO(data))


def path(rate, p, response):
    label, n = RATES[rate]
    if response:
        return f"data_repository/Data_Fig{n}/Fig{n}_P{p}dBm_Rsym{label}MHz.dat"
    return (f"data_repository/Data_Fig4/Fig4b-f_BER_Rsym{label}MHz/"
            f"BER_fc_{label}MHz_m{-p}dBm.txt")


def read(z, rate, p, response):
    rows = z.read(path(rate, p, response)).splitlines()
    data = {}
    for row in (rows if response else rows[2:]):
        words = row.split()
        assert len(words) == (7 if response else 2)
        freq = float(words[0])/100000
        assert freq.is_integer() and freq not in data
        data[int(freq)] = ([float(words[1]), float(words[3])] if response
                           else float(words[1]))
    assert list(data) == list(range(min(data), max(data)+1)) and set(GRID) <= data.keys()
    if not response:
        assert all(0 <= value <= 1 for value in data.values())
    return data


def triple(trace, c):
    return (trace[c-1]+trace[c]+trace[c+1])/3


def choose(columns, candidates=CENTERS, high=True):
    # break ties toward the lowest carrier
    sign = -1 if high else 1
    return min(candidates, key=lambda c: (sign*sum(triple(trace, c) for trace in columns), c))


def tune(z):
    save = {"source_sha256": SHA, "frequency_unit_hz": 100000, "powers_dBm": list(POWERS),
            "first_tick": GRID.start, "data": {}}
    for rate in RATES:
        tables = [read(z, rate, p, True) for p in POWERS]
        eps = [{c: row[c][0] for c in GRID} for row in tables]
        length = [{c: row[c][1] for c in GRID} for row in tables]
        save["data"][rate] = dict(
            epsilon_dB=[list(x.values()) for x in eps], length_mV=[list(x.values()) for x in length],
            fixed=choose(eps), adaptive=[choose([x]) for x in eps],
            amplitude=[choose([x]) for x in length], weak_fixed=choose([eps[0]]))
    return save


def save_or_check(name, obj):
    out = HERE / name
    if not out.exists():
        with out.open("xb") as f:
            f.write((json.dumps(obj, indent=2, allow_nan=False)+"\n").encode())
    if json.loads(out.read_bytes()) != obj:
        raise ValueError(f"{name} differs from recomputation")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    hashes("design.json")
    with archive(args.fetch) as source:
        result = tune(source)
    save_or_check("calibration.json", result)
    for r, entry in result["data"].items():
        print(r, "MBd, carrier in 100 kHz ticks", {k: v for k, v in entry.items()
                                                     if k in ("fixed", "adaptive", "amplitude")})
