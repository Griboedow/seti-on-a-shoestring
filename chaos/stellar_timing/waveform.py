"""Independent flux-level check of a bounded timing perturbation at 192 seconds."""
from dataclasses import replace
import sys
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter1d
from sources import STARS, HERE, table
from cycles import fit as harmonics, timing, DAY
from grid import panel, fit, score, codes, SC
from fetch import read, selection
from injections import embed


def warp(y, phase, delay, n):
    grid = np.arange(n)/n
    shape = gaussian_filter1d(np.interp(grid, phase, y, period=1.), 3, mode="wrap")
    # Keep the actual observing times, flags and unsmoothed residuals.
    return y+np.interp(phase-delay, grid, shape, period=1.)-np.interp(phase, grid, shape, period=1.)


def remeasure(stage, kic, rows, shift):
    p = STARS[kic][1]
    ref = pd.read_csv(HERE/"A_template.csv")
    ref = ref[ref.kic == kic]
    ref = (ref.real+1j*ref.imag).to_numpy()
    products = selection(stage)
    hashes = pd.read_csv(HERE/(stage+"_files.csv")).set_index("product").sha256
    result = []
    for r in products[products.kic == kic].itertuples():
        rec, (time, cad, sap, pdc) = read(r)
        assert rec["sha256"] == hashes[r.product]
        t = time/p
        for row in rows[rows["product"] == r.product].itertuples():
            first, last = np.searchsorted(t, [row.cycle, row.cycle+1])
            assert last-first == row.n
            u = t[first:last]-row.cycle
            delay = shift[len(result)]/(p*DAY)
            n = round(p*DAY/SC)
            y = warp(sap[first:last], u, delay, n)
            z = warp(pdc[first:last], u, delay, n)
            even = cad[first:last] % 2 == 0
            c = [harmonics(u[m], y[m]) for m in (even, ~even)] + [harmonics(u, z)]
            amp = abs((c[0][0]+c[1][0])/2)
            result.append([*timing(np.stack(c), ref, p), amp])
    return np.array(result)


def check(raw=False, save=False):
    frames = {s: pd.read_csv(HERE/(s+"_cycles.csv")) for s in "ABC"}
    path = HERE/"waveform.npz"
    store = {} if save else dict(np.load(path, allow_pickle=False))
    output = []
    for kic in sorted(STARS):
        rng = np.random.default_rng([90217, kic, 0])
        for stage, frame in frames.items():
            inp = panel(frame, kic)
            ideal, bits = embed(inp, 192, "binary", stage, rng)
            shift = ideal.timing[:, 0]-inp.timing[:, 0]
            key = stage+str(kic)
            if raw or save:
                new = remeasure(stage, kic, frame[frame.kic == kic], shift)
                if save:
                    store[key] = new
                else:
                    np.testing.assert_allclose(new, store[key], rtol=2e-6, atol=2e-4)
            measured = replace(inp, timing=store[key][:, :5], amp=store[key][:, 5])
            if stage == "A":
                d, theta = fit(measured)
            s = score(measured, d, theta)
            diff = (measured.timing-ideal.timing)[:, :2].mean(axis=1)
            err = abs(diff)
            x = measured.intervals()[:, :2].mean(axis=1)
            labels = codes(x, d, theta)
            output.append(dict(kic=kic, stage=stage, pulses=len(err), spacing_s=d, projection=s["projected"],
                               median_error_s=np.median(err), p95_error_s=np.quantile(err, .95),
                               max_error_s=max(err), passed=s["passed"], n=len(x),
                               errors=int((labels % 2 != bits).sum())))
    if save:
        assert not path.exists()
        np.savez_compressed(path, **store)
    return pd.DataFrame(output)


if __name__ == "__main__":
    print(table(check(raw="--raw" in sys.argv, save="--save" in sys.argv), "waveform").to_string(index=False))
