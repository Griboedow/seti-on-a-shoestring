"""Offline checks. Cached bytes, if present, must also reproduce the projections."""
import csv
import numpy as np
from archive import BLOCK, CACHE, CHANNELS, FILES, HEAD, HERE, H, N, ROOT, STEP, V, data, sha
from receiver import project, summaries, TONES
from run import locked


def read(name):
    with (HERE/name).open(encoding="utf-8",newline="") as f:
        return list(csv.DictReader(f))


def check_values(rows, expected):
    assert len(rows) == len(expected)
    for row, model in zip(rows,expected,strict=True):
        assert row.keys() == model.keys()
        for key,value in model.items():
            if isinstance(value,str):
                assert row[key] == value
            else:
                np.testing.assert_allclose(float(row[key]),value,rtol=1e-10,atol=1e-12)


def check():
    f = locked()
    c,p = f["channel"],f["pol"]
    assert c == 57 and p == 0 and f["cal_steps"] == 128
    stored = 0
    size = 0
    train, later = read("training.csv"), read("validation.csv")
    wanted = [(V,i,j) for i in range(16) for j in ((-1,*CHANNELS) if i<2 else (-1,c))]
    held = [(s,i,j) for s,indices in ((V,range(16,32)),(H,range(6))) for i in indices for j in (-1,c)]
    for row,(s,i,j) in zip(train+later,wanted+held,strict=True):
        assert (row["source"],int(row["block"]),int(row["channel"])) == (s,i,j)
        file, tag, overlap, _ = FILES[s]
        assert row["url"] == ROOT+file and row["etag"] == tag
        first = i*(BLOCK+HEAD)+(HEAD+j*N*4 if j>=0 else 0)
        length = HEAD if j<0 else N*4
        size += length
        assert int(row["start"]) == first and int(row["end"]) == first+length-1
        if j<0:
            assert int(row["pktidx"])*32 == i*(N-overlap)
        assert len(bytes.fromhex(row["sha256"])) == 32
        path = CACHE/f"{s}_{i}_{j}.bin"
        if path.exists():
            assert sha(path.read_bytes()) == row["sha256"]
            stored += 1
    assert len(train) == len(wanted) and len(later) == len(held)
    print(size,"unique requested bytes,",stored,"cached ranges checked")
    raw = read("projections.csv")
    assert len(raw) == 176*len(TONES)
    totals, lags = [], []
    for src, n, indices, offset in ((V,128,range(16,32),128),(H,48,range(6),0)):
        rows = [r for r in raw if r["source"] == src]
        assert [(int(r["step"]),int(r["tone"])) for r in rows] == [(i,j) for i in range(n) for j in TONES]
        y = np.array([complex(float(r["real"]),float(r["imag"])) for r in rows]).reshape(n,-1)
        if stored == len(wanted)+len(held):
            if src == V:
                data(V,(15,16),c)
            x = data(src, indices, c)[:,p]
            z = project(x,offset,f)
            np.testing.assert_allclose(y,z,rtol=1e-8,atol=1e-10)
            # Signed complex float avoids -128 overflow in the original byte format.
            rng = np.random.default_rng(57386)
            signs = rng.permutation(np.tile([-1,1],n//4))
            pairs = x[:n*STEP].reshape(n,STEP)[1::2]
            assert np.array_equal(abs(pairs),abs(pairs*signs[:,None].astype(np.float32)))
            mixed = x.copy()
            mixed[:n*STEP].reshape(n,STEP)[1::2] *= signs[:,None]
            np.testing.assert_allclose(project(mixed,offset,f)[1::2,16],signs*y[1::2,16],atol=1e-10)
        overall, curves = summaries(src,y)
        totals.append(overall)
        lags.extend(curves)
    check_values(read("results.csv"),totals)
    check_values(read("lags.csv"),lags)
    print("Frozen forecast, sampled ranges, step order, powers, phase scores and challenges verified.")


if __name__ == "__main__":
    check()
