"""Acquire one pulse longitude on the first sixteen rotations of detected power."""
import json
import struct
import numpy as np
from archive import HERE, PERIOD, FHEADER, FSIZE, get, ledger, receipt, pin

PLAN = ["protocol.md", "archive.py", "gate.py", "../sector_reference/angles.py"]
GATE = ["plan.json", "filter.csv", "profiles.npy", "gate.json"]
DT = 1024/2929687.5
ROWS = int(16*PERIOD/DT)
FREQ = 5751.46484375-.3662109375*np.arange(512)
K = 2048


def jobs():
    return [(-1, 0, FHEADER)]+[(-1, FHEADER+i*2048, min(2048, ROWS-i)*2048)
                              for i in range(0, ROWS, 2048)]


def fold(fetch=False):
    chunks, rows = [], []
    for job in jobs():
        b = get(job, fetch)
        chunks.append(b)
        rows.append(receipt(job, b))
    ledger("filter.csv", rows, write=fetch)
    h = chunks[0]
    assert h.endswith(b"HEADER_END") and b"DIAG_PSR_J0332+5434" in h
    assert (FSIZE-FHEADER)%2048 == 0
    for key, value in dict(nchans=512, nifs=1, nbits=32, fch1=FREQ[0], foff=FREQ[1]-FREQ[0],
                           tsamp=DT, tstart=57991+49387/86400).items():
        pos = h.index(key.encode())+len(key)
        f = "<i" if isinstance(value, int) else "<d"
        assert abs(struct.unpack_from(f, h, pos)[0]-value) < 1e-12
    x = np.frombuffer(b"".join(chunks[1:]), dtype="<f4").reshape(ROWS, 512)
    assert np.isfinite(x).all()
    med = np.median(x, axis=0)
    t = (np.arange(ROWS)+.5)*DT
    profiles = []
    for half in (range(8, 256), range(256, 504)):
        num, den = np.zeros(K), np.zeros(K)
        for k in half:
            if med[k] <= 0:
                continue
            delay = 4148.808*26.7641*(FREQ[k]**-2-5656.25**-2)
            cell = np.floor((t-delay)*(K/PERIOD)).astype(int) % K
            num += np.bincount(cell, weights=x[:, k]/med[k], minlength=K)
            den += np.bincount(cell, minlength=K)
        assert np.all(den > 0)
        profiles.append(num/den)
    return np.array(profiles)


def choose(profiles):
    sm = np.mean([np.roll(profiles, j, axis=1) for j in range(-8, 9)], axis=0)
    i = int(sm.mean(axis=0).argmax())
    med = np.median(sm, axis=1)
    scale = 1.4826*np.median(abs(sm-med[:, None]), axis=1)
    z = (sm[:, i]-med)/scale
    return dict(bin=i, longitude=(i+.5)/K, rows=ROWS, first_mhz=float(FREQ[0]),
                peak_over_baseline=(sm[:, i]/med-1).tolist(), robust=z.tolist(),
                pulse=bool(np.all(z >= 6)))


def check(raw=False):
    pin("plan.json", PLAN)
    pin("gate_lock.json", GATE)
    profiles = np.load(HERE/"profiles.npy")
    assert profiles.shape == (2, K)
    if raw:
        np.testing.assert_allclose(fold(), profiles, rtol=1e-10)
    r = choose(profiles)
    old = json.loads((HERE/"gate.json").read_text())
    for k in r:
        np.testing.assert_allclose(r[k], old[k], rtol=1e-9)
    return old


if __name__ == "__main__":
    pin("plan.json", PLAN, True)
    p = fold(fetch=True)
    if not (HERE/"profiles.npy").exists():
        np.save(HERE/"profiles.npy", p)
    r = choose(p)
    if not (HERE/"gate.json").exists():
        (HERE/"gate.json").write_bytes((json.dumps(r, indent=2)+"\n").encode())
    pin("gate_lock.json", GATE, True)
    print(check(), flush=True)
