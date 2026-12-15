"""Reduce CHIME/FRB beamformed voltages in batches without rolling padded samples."""
from pathlib import Path
import hashlib
import json
import sys

import numpy as np

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent/"bright_grid"))
import exposure

N = exposure.N = 1536
NAMES = ("FRB20190624B", "FRB20190423A", "FRB20190617A")
K = 1/.000241
BATCH = 6


def sha(a):
    return hashlib.sha256(a.tobytes()).hexdigest()


def common(dataset, indices, shifts, trim):
    """Align the intersection of real two-feed samples in valid, contiguous channels."""
    keep = []
    counts = dict(empty=0, interrupted=0)
    lower, upper = [], []
    for pos in range(0, len(dataset), BATCH):
        span = slice(pos, pos+BATCH)
        joint = np.isfinite(dataset[span]).all(axis=1)
        for j in np.flatnonzero(indices[span]):
            r = joint[j]
            i = pos + j
            if not r.any():
                counts["empty"] += 1
                continue
            start = r.argmax()
            stop = len(r) - r[::-1].argmax()
            if not r[start:stop].all():
                counts["interrupted"] += 1
                continue
            lower.append(int(start + shifts[i]))
            upper.append(int(stop + shifts[i]))
            keep.append(int(i))
    lo, hi = max(lower)+trim, min(upper)-trim
    if hi-lo < 2*N:
        raise ValueError(f"Insufficient common interval [{lo},{hi}), {len(keep)} channels")
    return np.array(keep), lo, hi, counts


def correct(spectrum, offset, freq, dm):
    from scipy.fft import ifft
    center = freq[:, None]
    angle = (2*np.pi*1e6*K*dm) * offset**2 / (offset+center) / center**2
    return ifft(spectrum*np.exp(1j*angle)[:, None, :], axis=-1, overwrite_x=True)


def stokes(volts, freq, meta):
    x, y = volts
    y = y*np.exp(1j*np.deg2rad(360*meta["lag_s"]*freq*1e6 + meta["lag_phi"]))
    xx, yy = abs(x)**2, abs(y)**2
    psi = meta["rm_qu"] * (299.792458/freq)**2 + np.deg2rad(meta["psi0_qu"])
    p = (xx-yy + 2j*(x*y.conj()).real)*np.exp(-2j*psi)
    return xx+yy, p


def normalize(i, p):
    def edges(v):
        n = len(v)//4
        return np.r_[v[:n], v[-n:]]
    base = edges(i)
    std = base.std()
    if not np.isfinite(std) or std <= 0:
        return None
    return (i-base.mean())/std, (p-edges(p).mean())/std


def compare_power(z, source):
    calc = abs(z)**2
    valid = np.isfinite(source)
    if not valid.any():
        return None
    a, b = calc[valid], source[valid].astype(float)
    return [int(valid.sum()), float(np.linalg.norm(a-b)/np.linalg.norm(b)),
            float(np.corrcoef(a, b)[0, 1])]


def reduce_file(f, dm):
    from scipy.fft import fft, fftfreq
    ds = f["tiedbeam_baseband"]
    power = f["tiedbeam_power"]
    dt = float(f.attrs["delta_time"])
    n = ds.shape[-1]
    assert dt == 2.56e-6 and ds.shape == power.shape and ds.shape[1] == 2
    meta = {k:float(power.attrs[k]) for k in ("DM_coherent", "lag_s", "lag_phi", "psi0_qu", "rm_qu")}
    assert np.isfinite(list(meta.values())).all()
    freq = f["index_map/freq"]["centre"]
    ids = f["index_map/freq"]["id"].astype(int)
    np.testing.assert_allclose(freq, 800-ids*400/1024, rtol=0, atol=1e-10)
    good = np.isin(ids, np.arange(1024)[f["index_map/good_channels"][:]])
    assert len(set(ids)) == len(ds)
    time = f["time0"]["ctime"]
    delay = K*dm*(freq**-2 - freq.max()**-2)
    shift = np.rint((time-time.min()-delay)/dt).astype(int)
    trim = int(np.ceil(.005/dt))
    kept, lo, hi, rejected = common(ds, good, shift, trim)
    targets = set(kept[np.linspace(0, len(kept)-1, 8, dtype=int)])
    checks = []
    offset = fftfreq(n, d=dt*1e6)
    inten = np.zeros((2, hi-lo))
    pol = np.zeros_like(inten, complex)
    taken = []
    for pos in range(0, len(ds), BATCH):
        jj = kept[(kept >= pos) & (kept < pos+BATCH)]
        if len(jj) == 0:
            continue
        raw = ds[pos:pos+BATCH][jj-pos].astype(complex)
        ft = fft(np.nan_to_num(raw, copy=False), axis=-1, overwrite_x=True)
        volts = correct(ft, offset, freq[jj], dm)
        for j, index in enumerate(jj):
            channel = int(ids[index])
            band = channel%2
            seg = slice(lo-shift[index], hi-shift[index])
            assert 0 <= seg.start < seg.stop <= n
            sample = volts[j, :, seg]
            if index in targets:
                exact = correct(ft[j:j+1], offset, freq[index:index+1], meta["DM_coherent"])
                ref = power[index, :, seg]
                checks.append(dict(channel=channel, archived_dm=compare_power(exact[0, :, seg], ref),
                                   catalog_dm=compare_power(sample, ref)))
            v = normalize(*stokes(sample, freq[index], meta))
            if v is not None:
                inten[band] += v[0]
                pol[band] += v[1]
                taken.append(channel)
    assert np.isfinite(inten).all() and np.isfinite(pol).all()
    counts = np.bincount(np.array(taken)%2, minlength=2)
    assert (counts > 0).all()
    center = int(np.argmax(np.convolve(inten.sum(axis=0), np.ones(32), mode="valid")))+16
    on = center-N//2
    off = 0 if 2*center >= hi-lo else hi-lo-N
    if not (0 <= on <= hi-lo-N and abs(off-on) >= N):
        raise ValueError(f"Incomplete or overlapping windows {on}, {off}, {hi-lo}")
    def windows(x):
        return np.stack([x[:, i:i+N] for i in (on, off)]) - x[:, off:off+N].mean(axis=-1, keepdims=True)
    i, p = windows(inten), windows(pol)
    low = float(freq[kept].min())
    edge = K*dm*((low-.5/(dt*1e6))**-2-low**-2)
    note = dict(dm=dm, header=meta, n=n, dt_s=dt, earliest_ctime=float(time.min()),
                highest_MHz=float(freq.max()), recorded=len(ds), good=int(good.sum()), **rejected,
                no_variance=len(kept)-len(taken), used=counts.tolist(),
                ids_sha256=sha(np.asarray(taken, dtype="<u2")), common=[lo,hi], trim=trim,
                on=[lo+on, lo+on+N], blank=[lo+off, lo+off+N],
                edge_delay_ms=1e3*edge, on_margin_ms=1e3*dt*(trim+min(on, hi-lo-on-N)),
                power_checks=checks)
    return i, p, note


def info(x, off):
    w, sigma = exposure.weights(x, off)
    cut = exposure.split(w)
    result = dict(cut=cut, reverse_cut=exposure.split(w[::-1]),
                  off_sigma=np.round(sigma.ravel(), 8).tolist(),
                  active_sha256=sha(np.packbits(w>0)), exposure=[])
    for ix, wt, good, eff in exposure.regions(w, cut):
        runs = exposure.run_lengths(w[ix])
        result["exposure"].append(dict(start=ix.start, stop=ix.stop,
            active=[int(np.count_nonzero(v)) for v in wt],
            effective=[round(v,5) for v in eff], runs=len(runs),
            longest=int(runs.max(initial=0)), coverage=bool(good)))
    return result


def data():
    report = json.loads((HERE/"masks.json").read_bytes())
    with np.load(HERE/"profiles.npz", allow_pickle=False) as archive:
        for name in NAMES:
            i, p = archive[name+"_i"], archive[name+"_p"]
            assert i.shape == p.shape == (2,2,N)
            assert np.isfinite(p).all() and np.isfinite(i).all()
            assert info(*p) == report[name]["weights"]
            yield name, *p, report[name]["weights"]["cut"]


def run(create=False, development=False):
    import h5py
    import retrieve
    files = json.loads((HERE/"sources.json").read_bytes()) if not development else {}
    records = retrieve.selected()
    reports, arrays = {}, {}
    for j, name in enumerate(NAMES):
        filename = retrieve.FILES[j]
        path = retrieve.CACHE/filename
        if not development:
            assert retrieve.verify(path, files[filename]) == files[filename]["sha256"]
        assert records[j]["tns_name"] == name
        with h5py.File(path, "r") as f:
            i, p, d = reduce_file(f, float(records[j]["DM"]))
        d["weights"] = info(*p)
        d["peak_I_snr"] = float(i[0].sum(axis=0).max()/i[1].sum(axis=0).std())
        arrays[name+"_i"], arrays[name+"_p"] = i, p
        reports[name] = d
        print(name, d["used"], d["common"], d["on"], d["blank"],
              d["weights"]["cut"], [v["effective"] for v in d["weights"]["exposure"]],
              d["power_checks"][0], flush=True)
        if development:
            return
    summary = HERE/"masks.json"
    dest = HERE/"profiles.npz"
    if create and not dest.exists() and not summary.exists():
        np.savez_compressed(dest, **arrays)
        summary.write_bytes((json.dumps(reports, indent=2, allow_nan=False)+"\n").encode())
    with np.load(dest, allow_pickle=False) as old:
        for k, v in arrays.items():
            np.testing.assert_allclose(v, old[k], atol=1e-7, rtol=1e-8)
    from audit import same
    same(reports, json.loads(summary.read_bytes()), tol=1e-8)
    list(data())


if __name__ == "__main__":
    run("--create" in sys.argv, "--development" in sys.argv)
