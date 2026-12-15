"""Fixed spin lag. Train once on A, keep both diagnostic bins on B and C."""
from scipy.fft import fft
from pilot import CENTRAL, FILES
from acquire import (HERE, N, T, IDX, OFFSETS, FREQ, FS, P, SAMPLES, raw, jobs,
                     fetch, lock, np, pd, json)
import sys

KEYS = ["protocol.md", "pilot_lock.json", "field.py", "A_ranges.csv", "forecast.json"]
COARSE = np.flatnonzero(CENTRAL)
OFFSET = np.fft.fftfreq(T)/N
NU = np.fft.fftfreq(N)[COARSE, None]+OFFSET


def load(stage, lon):
    cube = np.empty((2, 32, len(COARSE)*T), np.complex64)
    for j, (name, start, count) in enumerate(jobs(stage, lon)):
        k, off = divmod(j, 2)
        y = fft(raw(name).reshape(-1, N), axis=1)
        band = y[OFFSETS[COARSE, None]+np.arange(T), COARSE[:, None]]
        error = start-((IDX[stage]+k+lon+off*.5)*P*FS-SAMPLES/2)
        cube[off, k] = (fft(band, axis=1)*np.exp(-2j*np.pi*NU*error)/np.sqrt(SAMPLES)).ravel()
    return cube


def metrics(x):
    power = (abs(x)**2).mean(axis=1, dtype=float)
    differences = x[:, 1:]*np.conj(x[:, :-1])
    corr = (differences/np.maximum(abs(differences), 1e-20)).mean(axis=1, dtype=complex)
    return power[0]/np.maximum(power[1], 1e-20), corr[0], corr[1]


def select(x):
    ratio, on, off = metrics(x)
    noise = (abs(x[1])**2).reshape(32, -1, T).mean(axis=(0, 2), dtype=float)
    q = noise/np.median(noise)
    use = (q >= .25) & (q <= 4)
    eligible = (ratio >= 2) & np.repeat(use, T)
    score = abs(on)-abs(off)
    best = int(np.argmax(np.where(eligible, score, -np.inf) if eligible.any() else score))
    diagnostic = int(abs(on).argmax())
    def bin_info(b):
        return dict(bin=b, coarse=int(COARSE[b//T]), fine=b % T,
                    mhz=438+20*float(NU.ravel()[b]), angle=float(np.angle(on[b])),
                    lead=float(score[b]), admitted=bool(eligible[b]))
    return dict(primary=bin_info(best), strongest=bin_info(diagnostic), n=int(eligible.sum()),
                searched=int(len(on)), excluded=COARSE[~use].tolist())


def predict(x, angle):
    ratio, on, off = metrics(x)
    projected = (on*np.exp(-1j*angle)).real
    ok = (ratio >= 2) & (projected >= .5) & (abs(off) < .35)
    return dict(ratio=ratio, coherence=abs(on), angle=np.angle(on),
                projected=projected, off=abs(off), passed=ok)


def run(stage):
    lock("pilot", FILES)
    lon = json.loads((HERE/"pilot.json").read_text())["longitude"]
    if stage != "A":
        lock("A", KEYS)
    fetch(stage, lon)
    x = load(stage, lon)
    f = HERE/"forecast.json"
    if stage == "A":
        result = select(x)
        if not f.exists():
            f.write_bytes((json.dumps(result, indent=2)+"\n").encode())
        old = json.loads(f.read_text())
        for key in ["primary", "strongest"]:
            assert old[key]["bin"] == result[key]["bin"]
            assert np.isclose(old[key]["angle"], result[key]["angle"], atol=1e-5)
        assert old["excluded"] == result["excluded"]
        lock("A", KEYS, True)
    rule = json.loads(f.read_text())
    inband = ~np.isin(COARSE, rule["excluded"])
    p = (abs(x)**2).reshape(2, 32, -1, T).mean(axis=3, dtype=float)
    p /= np.maximum(p[1].mean(axis=0), 1e-20)
    bands = {}
    for key, keep in [("low", FREQ[COARSE] < 438), ("high", FREQ[COARSE] > 438),
                      ("all", inband)]:
        use = inband & keep
        for g, gate in enumerate(("on", "off")):
            bands[key+"_"+gate] = p[g][:, use].mean(axis=1)
        z = bands[key+"_on"]-bands[key+"_off"]
        print(stage, key, z.mean(), z.std(ddof=1)/np.sqrt(32), flush=True)
    pd.DataFrame(bands).to_csv(HERE/(stage+"_spin.csv"), float_format="%.11g",
                               index=False, lineterminator="\n")
    rows = []
    bins = {}
    for key in ("primary", "strongest"):
        item = rule[key]
        u = x[:, :, item["bin"]].astype(complex)
        for g, gate in enumerate(("on", "off")):
            bins[key+"_"+gate+"_i"] = u[g].real
            bins[key+"_"+gate+"_q"] = u[g].imag
        res = predict(u, item["angle"])
        rows.append(dict(track=key, **res))
        print(stage, key, item["mhz"], res)
    pd.DataFrame(rows).to_csv(HERE/(stage+"_phase.csv"), index=False, lineterminator="\n")
    pd.DataFrame(bins).to_csv(HERE/(stage+"_coeff.csv"), index=False, lineterminator="\n")


if __name__ == "__main__":
    for st in sys.argv[1:]:
        assert st in IDX
        run(st)
