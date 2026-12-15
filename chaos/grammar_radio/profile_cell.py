"""Descriptive timing profile for the already selected cell."""
import numpy as np
from recheck import frame
from search import HERE, inputs, cached, locked


if __name__ == "__main__":
    locked()
    seq = inputs.schedule()[150:156]
    log = {r["key"]: r["digest"] for f in ("training.csv", "later.csv") for r in inputs.read(HERE/f)}
    out = []
    for i, x in enumerate(cached(seq, log)[:, 1]):
        x = x[np.isfinite(x).all(axis=1)]
        z = x-x.mean(axis=1, keepdims=True)
        ac = np.fft.irfft(np.sum(abs(np.fft.rfft(z, n=4096))**2, axis=0))
        j = 2+np.argmax(abs(ac[2:49]))
        out.append(dict(scan=i, source=seq[i]["source"], lag=j, rho=ac[j]/ac[0], frame=frame(x)))
    inputs.save(HERE/"profile.csv", out)
