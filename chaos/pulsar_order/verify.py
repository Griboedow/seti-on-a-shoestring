"""Offline replay of pulse detection, complete blind rule search and controls."""
from order import (HERE, SCR, pd, np, NB, uniform_filter1d, checksum, evaluate, MASK,
                   hashlib)
from fetch import NAMES
from inject import trials
import sys


def main():
    checksum()
    frozen = pd.read_csv(HERE/"rules.csv", index_col=[0, 1, 2])
    assert MASK.shape == (76, 24) and (MASK.sum(axis=1) == 12).all()
    physical = []
    for v in "ABC":
        def read(name):
            return pd.read_csv(HERE/(v+"_"+name+".csv"))
        p, f, s = read("pulses"), read("folds"), read("profiles")
        files = read("files")
        assert list(files.source) == list(NAMES)
        for r in files.itertuples():
            assert r.sha256 not in physical and len(r.sha256) == 64
            assert NAMES[r.source]["ABC".index(v)].replace(":", "%3A") in r.url
            physical.append(r.sha256)
            if "--raw" in sys.argv:
                for ext, digest in [(".fil", r.sha256), (".txt", r.header_hash)]:
                    with (SCR/(r.source+v+ext)).open("rb") as file:
                        assert hashlib.file_digest(file, "sha256").hexdigest() == digest
        for row in f.itertuples():
            seq = p[p.source == row.source]
            assert len(seq) == row.rotations and (np.diff(seq.rotation) == 1).all()
            assert np.isfinite(seq.drop(columns=["source"]).to_numpy()).all()
            y = s[s.source == row.source][["low", "high"]].to_numpy().T
            shape = uniform_filter1d(y, 15, axis=1, mode="wrap")
            assert shape.shape == (2, NB)
            center = int(shape.sum(axis=0).argmax())
            assert (center+.5)/NB == row.longitude
            bg = shape[:, abs((np.arange(NB)-center+NB/2) % NB-NB/2) > .10*NB]
            base = np.median(bg, axis=1)
            z = (shape[:, center]-base)/(1.4826*np.median(abs(bg-base[:, None]), axis=1))
            np.testing.assert_allclose(z, [row.low_z, row.high_z], rtol=1e-7)
            assert bool(min(z) >= 5) == row.detected == (row.source == "B0329+54")
            assert np.array_equal((shape.argmax(axis=1)-center+NB//2) % NB-NB//2,
                                  [row.low_offset, row.high_offset])
        exp = evaluate(p, f, None if v == "A" else frozen)
        if v == "C":
            exp["diagnostic_only"] = exp.source == "B2111+46"
            assert np.array_equal(f.diagnostic_only, f.source == "B2111+46")
        pd.testing.assert_frame_equal(exp, read("scores"), check_exact=False, atol=1e-9)
        assert not exp.passed.any() and not exp.ordered.any()
        assert len(p[p.source == "B0329+54"]) == 419
        assert np.array_equal(exp.rule, frozen.rule)
    pd.testing.assert_frame_equal(trials(), pd.read_csv(HERE/"sensitivity.csv"))
    print("Pulsar orders: 6 folds, 1,257 usable B0329+54 rotations, 0/4 rules, 1,520 injections.")


if __name__ == "__main__":
    main()
