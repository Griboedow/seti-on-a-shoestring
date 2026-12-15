"""Reproduce the whole phase sweep and audit the robust decision counts."""
from math import pi
import numpy as np
import pandas as pd
from replay import HERE, SOURCE, ARMS, lock, run, EPSILON, DELTA, DRIFT


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    lock()
    d = pd.read_csv(HERE/"decisions.csv")
    pd.testing.assert_frame_equal(d, run(), rtol=2.e-11, atol=1.e-11)
    assert len(d) == 160 and not d.duplicated(["source", "h", "arm"]).any()
    assert d.correct.ge(d.certified).all() and d.correct.le(d.alternatives).all()
    assert d.best_ref.ge(d.median_ref).all()
    z = pd.read_csv(SOURCE/"projections.csv")
    for source, expected in (("VOYAGER1", 128), ("HIP113357", 48)):
        a = z[z.source.eq(source) & z.tone.eq(0)]
        assert len(a) == expected
        phase = np.angle(a.real.to_numpy()+1j*a.imag.to_numpy())
        for row in d[d.source.eq(source)].itertuples():
            assert row.arm in ARMS
            h = row.h
            g = 1 if row.arm in ("weak", "direct") else 2
            e = (DELTA if row.arm == "uncertain" else EPSILON)*g**h
            e += sum(g**j for j in range(h))*DRIFT
            assert np.isclose(360*e, row.error_deg)
            kick = .25 if row.arm == "direct" else min(.25/g**h, DELTA)
            assert np.isclose(kick*360, row.kick_deg)
            assert np.isclose(kick*g**h*360, row.offset_deg)
            assert row.alternatives == (expected-h)*2
            # The signed sine must stay positive at the centre and both endpoints.
            # When the radius covers a quarter turn no sign has a strict guarantee.
            err = phase[h:]-phase[:-h]
            bits = np.array([-1, 1])[:, None]
            centre = err+bits*2*pi*kick*g**h
            hits = np.sin(centre)*bits > 0
            valid = hits & (e < .25)
            for sign in (-1, 1):
                valid &= np.sin(centre+sign*2*pi*e)*bits > 0
            assert row.correct == hits.sum() and row.certified == valid.sum()
    v = d[d.source.eq("VOYAGER1")].set_index(["h", "arm"])
    assert [v.at[(8, arm), "certified"] for arm in ARMS] == [120, 240, 240, 240, 0]
    assert v.at[(12, "doubling"), "overlap"]
    assert d[d.arm.eq("doubling")].certified.tolist() == d[d.arm.eq("linear_gain")].certified.tolist()
    assert (HERE/"window.png").is_file()
    print("Both signs, 16 delays, five controls, two pointings and 32 comparison tones verified.")
