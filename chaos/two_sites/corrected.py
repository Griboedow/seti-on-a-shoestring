"""Apply only the NRT axis correction validated by same-site receiver noise."""
import numpy as np
import pandas as pd

from axis import audit
from compare import evaluate
from reduction import HERE, nrt, profiles, N_OFF, BANDS, standardized, write_json


def corrected(first, create=False, raw=False):
    assert audit()[0] == "increasing"
    path = HERE / "nrt.npz"
    if create or raw:
        for key,x,_ in nrt.load():
            if key == "B2":
                y = nrt.normalize(key,x[:1])[0]
                good = np.sort(np.hstack(nrt.bands("B2")))
        freq = 1230 + 4*np.arange(128)
        sums, channels = {}, {}
        for key,(lo,hi) in BANDS.items():
            idx = good[(freq[good]>=lo) & (freq[good]<=hi)]
            sums[key] = standardized(y[idx].sum(axis=0), N_OFF)
            channels[key] = freq[idx].tolist()
        write_json("corrected_channels.json",channels,create)
        if create and not path.exists():
            np.savez_compressed(path,**sums)
    with np.load(path) as arrays:
        out = dict(arrays)
    for k in ("low","high"):
        assert out[k].shape == (14250,) and np.isfinite(out[k]).all()
        if raw or create:
            np.testing.assert_allclose(sums[k],out[k],rtol=2.e-9,atol=2.e-9)
    out["wb"] = first["wb"]
    return out


def retest(series, create=False):
    out = evaluate(series)
    for k,df in out.items():
        path = HERE / ("corrected_" + k + ".csv")
        if create and not path.exists():
            df.to_csv(path,index=False,float_format="%.14g",lineterminator="\n")
        pd.testing.assert_frame_equal(df,pd.read_csv(path),check_dtype=False,
                                      check_exact=False,rtol=2.e-8,atol=2.e-8)
    return out


if __name__ == "__main__":
    tab = retest(corrected(profiles(),True),True)
    print(tab["registration"].query("chosen").to_string(index=False))
    for k in ("scores","masks"):
        print(tab[k].query("shift_us == 0 and statistic == 'curvature'").to_string(index=False))
