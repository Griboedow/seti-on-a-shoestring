"""Acquire a spin gate before examining A, B or C."""
from scipy.fft import fft
from scipy.ndimage import uniform_filter1d
from acquire import HERE, FS, P, FREQ, OFFSETS, N, raw, jobs, fetch, lock, np, pd, json

CENTRAL = (abs(FREQ-438) <= 8) & (abs(FREQ-438) > .08)
FILES = ["protocol.md", "acquire.py", "pilot.py", "pilot.json", "pilot_ranges.csv", "pilot.csv"]


def pilot():
    k = min(count for name, start, count in jobs("pilot"))//N
    power = np.zeros((k, N))
    for name, start, count in jobs("pilot"):
        power += abs(fft(raw(name)[:k*N].reshape(k, N), axis=1))**2
    med = np.median(power, axis=0)
    rel = med/np.median(med[CENTRAL])
    power /= np.maximum(med, 1)
    good = CENTRAL & (rel > .25) & (rel < 4)
    good &= power.std(axis=0) < np.quantile(power[:, good].std(axis=0), .95)
    def fold(offset, use):
        idx = np.flatnonzero(use)
        y = power[(np.arange(k)[:, None]+offset[idx]) % k, idx].mean(axis=1)
        return uniform_filter1d(y, 128, mode="wrap")
    profiles = {"aligned": fold(OFFSETS, good),
                "reverse": fold(OFFSETS[(-np.arange(N)) % N], good),
                "zero": fold(OFFSETS*0, good),
                "low": fold(OFFSETS, good & (FREQ < 438)),
                "high": fold(OFFSETS, good & (FREQ > 438))}
    peak = int(profiles["aligned"].argmax())
    stats = dict(channels=int(good.sum()), longitude=(peak+.5)*N/(P*FS), frames=int(k))
    data = {"longitude": (np.arange(k)+.5)*N/(P*FS)}
    for name, y in profiles.items():
        sn = (y-np.median(y))/(1.4826*np.median(abs(y-np.median(y))))
        stats[name] = dict(peak=int(y.argmax()), sn=round(float(sn.max()), 4),
                           at_gate=round(float(sn[peak]), 4))
        data[name] = y
    print(json.dumps(stats), flush=True)
    (HERE/"pilot.json").write_bytes((json.dumps(stats, indent=2)+"\n").encode())
    pd.DataFrame(data).iloc[::8].to_csv(HERE/"pilot.csv", index=False,
                                       float_format="%.8g", lineterminator="\n")
    lock("pilot", FILES, True)


if __name__ == "__main__":
    pilot()
