"""Check the channel direction from shared receiver noise at one site."""
import hashlib
import tarfile

import numpy as np
import pandas as pd

from reduction import HERE, nrt, write_json, pin, standardized


def read_nrt():
    for key, x, _ in nrt.load():
        if key == "B2":
            good = np.sort(np.hstack(nrt.bands("B2")))
            a = nrt.normalize(key, x[:1])[0][good]
    with tarfile.open(nrt.FILE, "r|gz") as t:
        for m in t:
            if m.name == "b_59884.fil" and m.size == 70400404:
                buf = t.extractfile(m).read()
                break
    header = buf[:404]
    assert header.endswith(b"HEADER_END")
    for field, value in [(b"fch1", 1738.), (b"foff", -4.), (b"tsamp", 16.e-6)]:
        i = header.index(field) + len(field)
        assert np.isclose(np.frombuffer(header, dtype="<f8", offset=i, count=1)[0], value,
                          atol=1.e-12, rtol=1.e-10)
    r = np.frombuffer(buf, offset=404, dtype="<f4").reshape(-1,4,128)
    x = r[:,:2,:].sum(axis=1, dtype=float).T[:,5625:]
    freq = 1738. - 4*np.arange(128)
    sub = np.rint(10 * 219.377 / 2.41e-4 * (freq**-2 - freq[0]**-2) / 16.e-6).astype(int)
    # Ten equal subbins shifted and averaged, no circular roll.
    delay, f = np.divmod(sub, 10)
    y = np.array([((10-q)*z[k:k+9500] + q*z[k+1:k+9501])/10.
                  for z,k,q in zip(x, delay, f)])
    y = standardized(y, [(7500,9500)])
    peaks = [int(a[:,:3000].mean(axis=0).argmax()), int(y[:,:3750].mean(axis=0).argmax())]
    d = peaks[1] - peaks[0]
    assert 4000+d-2 >= 0 and 7000+d+2 <= y.shape[1]
    A = a[:,4000:7000]
    B = y[:,4000+d-2:7000+d+2]
    return A, B, good, dict(fil_sha256=hashlib.sha256(buf).hexdigest(),
                            calibrated_peak=peaks[0], filterbank_peak=peaks[1])


def audit(create=False, raw=False):
    pin()
    path = HERE / "noise.npz"
    if create or raw:
        a,b,good,meta = read_nrt()
        write_json("noise.json", meta, create)
        if create and not path.exists():
            cross = [np.corrcoef(a, b[:,j:j+3000])[:len(good),len(good):] for j in range(5)]
            np.savez_compressed(path, rho=np.array(cross), good=good)
    with np.load(path) as x:
        rho, idx = x["rho"], x["good"]
    assert rho.shape == (5,93,128) and np.isfinite(rho).all() and np.abs(rho).max() <= 1.+1.e-12
    np.testing.assert_array_equal(idx, np.sort(np.hstack(nrt.bands("B2"))))
    if raw or create:
        for j in range(5):
            direct = np.corrcoef(a, b[:,j:j+3000])[:len(idx),len(idx):]
            np.testing.assert_allclose(rho[j],direct,rtol=2.e-8,atol=2.e-8)
    rows = []
    for order, ch in [("decreasing",idx), ("increasing",127-idx)]:
        for j in range(5):
            vals = rho[j,np.arange(len(idx)),ch]
            best = rho[j].argmax(axis=1)
            rows.append(dict(order=order,delta=j-2,median=float(np.median(vals)),
                             highest=int((best==ch).sum()), n=len(idx)))
    df = pd.DataFrame(rows)
    out = HERE/"orientation.csv"
    if create and not out.exists():
        df.to_csv(out,index=False,float_format="%.14g",lineterminator="\n")
    pd.testing.assert_frame_equal(df,pd.read_csv(out),check_dtype=False,
                                  check_exact=False,rtol=1.e-8,atol=1.e-8)
    stats = df.groupby("order")["median"].max().sort_values()
    assert stats.iloc[-1] > .3 and stats.iloc[-1] - stats.iloc[0] > .2
    return stats.index[-1],df


if __name__ == "__main__":
    print(audit(create=True))
