"""Read the JIVE FITS-IDI table in validated byte ranges. No calibrated images."""
import hashlib
import io
import json
from pathlib import Path
import time
import warnings

import numpy as np


HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
ROOT = "https://archive.jive.nl/exp/EA035C_060607/fits/ea035c_1_1.IDI"
LENGTH, START, STRIDE = 1937813760, 46080, 24620
STAGES = {"pilot": (1, 63597, 32, 21*3600+44*60+28.125),
          "A": (1, 66765, 128, 21*3600+51*60+4.125),
          "B": (2, 11998, 128, 22*3600+38*60+49.125),
          "C": (3, 38735, 128, 26*3600+53*60+20.125)}
CENTERS = np.arange(300, 345)
OFFSETS = np.array([0]+[s*i for i in range(63, 109, 9) for s in (-1, 1)])
BASELINES = np.array([256*i+j for i in range(1, 9) for j in range(i, 9)])
RECORD = np.dtype([("uvw", ">f4", 3), ("day", ">f8"), ("time", ">f8"),
                   ("bl", ">i4"), ("freq", ">i4"), ("src", ">i4"),
                   ("sec", ">f4"), ("vis", ">f4", (512, 4, 3))])
assert RECORD.itemsize == STRIDE
PLAN = ["protocol.md", "archive.py"]
PILOT = ["plan.json", "pilot_ranges.json", "pilot.npz", "feature.json"]


def seal(name, files, create=False):
    hashes = {}
    for key in files:
        b = (HERE/key).read_bytes()
        if key.endswith((".py", ".md", ".csv", ".json")):
            b = b.replace(b"\r\n", b"\n")
        hashes[key] = hashlib.sha256(b).hexdigest()
    if create:
        write(name, hashes)
    assert json.loads((HERE/name).read_text()) == hashes, name


def write(key, data):
    path = HERE/key
    if not path.exists():
        path.write_bytes((json.dumps(data, indent=2, allow_nan=False)+"\n").encode())
    assert json.loads(path.read_text()) == data, key


def manifest(stage):
    n, row, count, _ = STAGES[stage]
    start = START+(row-1)*STRIDE
    pieces = [("header"+str(n), 0, START)]
    for i in range(0, count, 16):
        pieces.append((stage+f"_{i:03}", start+36*STRIDE*i, 36*STRIDE*16))
    return [dict(name=label+".bin", url=ROOT+str(n), start=a, length=m, total=LENGTH)
            for label, a, m in pieces]


def fetch(r, online):
    target = SCR/r["name"]
    a = r["start"]
    b = a+r["length"]-1
    assert b < LENGTH
    if not target.exists():
        if not online:
            raise FileNotFoundError(target)
        import requests
        SCR.mkdir(exist_ok=True)
        for attempt in range(4):
            time.sleep(.8*(2**attempt))
            try:
                head = {"Range":f"bytes={a}-{b}", "Accept-Encoding":"identity"}
                with requests.get(r["url"], headers=head, stream=True, timeout=(15, 70)) as response:
                    if response.status_code != 206 or response.headers.get("Content-Range") != f"bytes {a}-{b}/{LENGTH}":
                        raise IOError(f"unexpected HTTP range {response.status_code}")
                    body = response.content
                    if len(body) != r["length"]:
                        raise IOError("short range")
                    target.write_bytes(body)
                    break
            except OSError:
                if attempt == 3:
                    raise
    data = target.read_bytes()
    assert len(data) == r["length"]
    r["sha256"] = hashlib.sha256(data).hexdigest()
    return data


def headers(data):
    from astropy.io import fits
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="File may have been truncated")
        with fits.open(io.BytesIO(data)) as f:
            u = f["UV_DATA"]
            assert u.fileinfo()["datLoc"] == START
            expected = dict(NAXIS1=STRIDE, NAXIS2=78707, OBJECT="W75N", OBSERVER="EA035C",
                            NO_STKD=4, STK_1=-1, CDELT2=-1, MAXIS1=3, MAXIS2=4, MAXIS3=512,
                            REF_FREQ=1665260000., REF_PIXL=1, CHAN_BW=976.5625,
                            TFORM10="6144E", TTYPE10="FLUX", BSCALE=1., BZERO=0.)
            for k, v in expected.items():
                assert u.header[k] == v, k
            assert list(u.columns.names) == ["UU--SIN", "VV--SIN", "WW--SIN", "DATE", "TIME",
                                            "BASELINE", "FREQID", "SOURCE_ID", "INTTIM", "FLUX"]
            assert f["FREQUENCY"].data[0]["SIDEBAND"] == 1
            assert f["SOURCE"].data[0]["SOURCE"] == "W75N"
            assert f["SOURCE"].data[0]["SOURCE_ID"] == 1
            ant = f["ANTENNA"].data
            assert list(ant["ANNAME"]) == "JB WB EF MC UR ON TR NT".split()
            assert np.array_equal(ant["ANTENNA_NO"], np.arange(1, 9))
            assert all(i["POLTYA"] == "R" and i["POLTYB"] == "L" for i in ant)


def extract(stage, online=False):
    _, _, count, epoch = STAGES[stage]
    pieces = manifest(stage)
    headers(fetch(pieces[0], online))
    stations, tags = [], []
    for i, part in enumerate(pieces[1:]):
        b = fetch(part, online)
        block = np.frombuffer(b, dtype=RECORD).reshape(16, 36)
        assert np.all(block["src"] == 1) and np.all(block["freq"] == 1)
        assert np.all(block["sec"] == 4) and np.all(block["bl"] == BASELINES)
        seconds = ((block["day"]-2453893.5)+block["time"])*86400
        assert np.all(np.abs(seconds - (epoch + 4*(i*16 + np.arange(16)))[:,None]) < .0001)
        assert np.all(block["uvw"][:,[0,8]] == 0)
        tags.append(seconds[:,[0,8]])
        stations.append(block["vis"][:,[0,8]].astype(np.float32))
        if online:
            print(stage, i+1, "of", len(pieces)-1, flush=True)
    if online:
        write(stage+"_ranges.json", pieces)
    assert json.loads((HERE/(stage+"_ranges.json")).read_text()) == pieces
    vis = np.concatenate(stations, axis=0)
    assert vis.shape == (count,2,512,4,3)
    return np.concatenate(tags), vis


def bins(stage, center=None):
    k = CENTERS if stage == "pilot" else int(center)-int(stage=="C")+OFFSETS
    return k[:,None]+np.arange(-1,2)


def compile_data(stage, tags, vis, center=None):
    # The last dimension carries real, imaginary and statistical weight.
    k = bins(stage, center)
    assert k.min() >= 6 and k.max() < 512
    a = vis[:,:,k,:,:]
    ok = np.isfinite(a).all(axis=(-1,-2,-3)) & (a[...,2] > 0).all(axis=(-1,-2))
    z = a[...,0].astype(np.float64)+1j*a[...,1]
    z = np.where(ok[...,None], z.mean(axis=3), 0)
    return dict(times=tags, k=k, valid=ok, products=z)


def choose(d):
    n = d["valid"].sum(axis=0)
    m = d["products"].sum(axis=0)/np.maximum(n[...,None],1)
    ok = (n>=24) & (m[...,0].real > 0) & (m[...,1].real > 0)
    norm = np.sqrt(np.where(ok, m[...,0].real*m[...,1].real, 1.))
    rho = np.where(ok, abs(m[...,2])/norm, 0)
    j = int(np.argmax(rho.min(axis=0)))
    center = int(CENTERS[j])
    return dict(center=center, frequency_hz=1665260000+976.5625*center,
                usable=n[:,j].tolist(), rho=rho[:,j].tolist(), eligible=bool(rho[:,j].min() >= .12))


def reduction(stage, center=None, online=False, raw=False):
    path = HERE/(stage+".npz")
    if online or raw:
        t, v = extract(stage, online)
        expected = compile_data(stage, t, v, center)
        if online and not path.exists():
            np.savez_compressed(path, **expected)
    with np.load(path) as a:
        d = dict(a)
    for record, spec in zip(json.loads((HERE/(stage+"_ranges.json")).read_text()),manifest(stage), strict=True):
        assert len(record.pop("sha256")) == 64 and record == spec
    _, _, count, epoch = STAGES[stage]
    np.testing.assert_array_equal(d["k"], bins(stage, center))
    assert d["times"].shape == (count, 2)
    assert np.all(abs(d["times"]-(epoch+4*np.arange(count))[:,None]) < .0001)
    assert d["valid"].shape == (count, 2, len(d["k"]))
    assert d["products"].shape == (*d["valid"].shape, 4)
    assert np.isfinite(d["products"]).all() and (d["products"][~d["valid"]] == 0).all()
    if online or raw:
        for key in d:
            np.testing.assert_array_equal(d[key], expected[key])
    return d


if __name__ == "__main__":
    seal("plan.json", PLAN, True)
    pilot = reduction("pilot", online=True)
    found = choose(pilot)
    write("feature.json", found)
    seal("pilot_lock.json", PILOT, True)
    print(found)
