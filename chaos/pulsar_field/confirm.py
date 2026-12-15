"""Post-test gate quality check on two separate intervals."""
from concurrent.futures import ThreadPoolExecutor
from acquire import HERE, N, FS, P, FREQ, OFFSETS, raw, request, np, pd, json
from pilot import CENTRAL, fft, uniform_filter1d

START = (112, 488)


def extra():
    for index in START:
        for i in range(index, index+32):
            a = round(i*FS*P)
            yield (f"check{i}", a, round((i+1)*FS*P)-a)


def run():
    jobs = list(extra())
    with ThreadPoolExecutor(max_workers=4) as pool:
        rows = list(pool.map(request, jobs))
    path = HERE/"check_ranges.csv"
    if path.exists():
        pd.testing.assert_frame_equal(pd.read_csv(path), pd.DataFrame(rows))
    else:
        pd.DataFrame(rows).to_csv(path, index=False, lineterminator="\n")
    stats = json.loads((HERE/"pilot.json").read_text())
    k, peak = stats["frames"], stats["aligned"]["peak"]
    out, curves = [], []
    for j, index in enumerate(START):
        y = np.zeros((k, N))
        meds = []
        for name, a, count in jobs[j*32:j*32+32]:
            p = abs(fft(raw(name)[:k*N].reshape(k, N), axis=1))**2
            med = np.median(p[::8], axis=0)
            meds.append(med)
            y += np.minimum(p/np.maximum(med, 1), 10)
        rel = np.median(meds, axis=0)
        rel /= np.median(rel[CENTRAL])
        y /= np.maximum(np.median(y, axis=0), 1)
        good = CENTRAL & (rel > .25) & (rel < 4)
        good &= y.std(axis=0) < np.quantile(y[:, good].std(axis=0), .90)
        data = {"start": index, "frame": np.arange(k)}
        for band, use in [("aligned", good), ("reverse", good), ("low", good & (FREQ < 438)),
                          ("high", good & (FREQ > 438))]:
            off = OFFSETS if band != "reverse" else OFFSETS[(-np.arange(N)) % N]
            ch = np.flatnonzero(use)
            z = y[(np.arange(k)[:, None]+off[ch]) % k, ch].mean(axis=1)
            z = uniform_filter1d(z, 128, mode="wrap")
            z = (z-np.median(z))/(1.4826*np.median(abs(z-np.median(z))))
            offset = ((int(z.argmax())-peak+k//2) % k-k//2)*N/FS*1000
            out.append(dict(start=index, band=band, n=len(ch), at_gate=z[peak],
                            maximum=z.max(), displacement_ms=offset))
            data[band] = z
        curves.append(pd.DataFrame(data).iloc[::8])
    print(pd.DataFrame(out).to_string(index=False))
    pd.DataFrame(out).to_csv(HERE/"gate_check.csv", index=False, lineterminator="\n")
    pd.concat(curves).to_csv(HERE/"gate_shapes.csv", float_format="%.8g",
                             index=False, lineterminator="\n")


if __name__ == "__main__":
    run()
