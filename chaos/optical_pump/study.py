"""Reproduce the optical schedule, phase controls and conditional sensitivity."""
import argparse
import json

from extract import DELTA, HERE, SOURCES, check, extract, np


def chains(mask):
    indices = np.flatnonzero(mask)
    if not len(indices):
        return []
    return np.split(indices, np.where(np.diff(indices) != 1)[0]+1)


def keep(mask):
    runs = [r for r in chains(mask) if len(r) >= 2]
    if not runs:
        return np.array([], int), np.array([], int)
    return np.concatenate(runs), np.concatenate([np.roll(r, -1) for r in runs])


def criteria(s):
    c2 = np.cos(2*s).mean(axis=0).min()
    c4 = abs(np.cos(4*s).mean(axis=0)).max()
    sign = np.sin(s) >= 0
    frac = sign.mean(axis=0)
    minority = np.minimum(frac, 1-frac).min()
    agree = np.mean(sign[:, 0] == sign[:, 1])
    return dict(cos2=c2, cos4=c4, minority=minority, sign_agreement=agree,
                signs=bool(c2 >= .4 and c4 <= .35 and minority >= .2 and agree >= .80))


def correct(values):
    return (np.sin(values) >= 0) == np.array([True, False])[:, None, None]


def performance(arr, scheduled):
    joint = arr.all(axis=2)
    return dict(arm=arr.mean(axis=(0, 1)).tolist(), joint=joint.mean(),
                scheduled=joint.sum()/(2*scheduled), both_correct=int(joint.sum()))


def confidence(index, on, off):
    """Whole blocks of eight scheduled packets, retaining both signs and arms."""
    _, bins = np.unique(index//8, return_inverse=True)
    count = np.bincount(bins)
    if len(count) < 4:
        return None
    use = np.random.default_rng(76013).integers(len(count), size=(4096, len(count)))
    scores = []
    for array in (on, off):
        subtotal = np.bincount(bins, weights=array.all(axis=2).mean(axis=0))
        scores.append(subtotal[use].sum(axis=1)/count[use].sum(axis=1))
    return dict(blocks=len(count), joint=np.percentile(scores[0], [2.5, 97.5]).tolist(),
                gain=np.percentile(scores[0]-scores[1], [2.5, 97.5]).tolist())


def panel(data, strong):
    z, se, common = (data[key] for key in ("z", "se", "common"))
    valid = np.all(np.isfinite(z), axis=(1, 2))
    if strong:
        valid &= np.all(se <= 1/3, axis=(1, 2))
    n = len(z)//4
    packets = valid[:4*n].reshape(n, 4).all(axis=1)
    index, shifted = keep(packets)
    ready = len(index) >= 32
    out = dict(cycles=len(valid), retained_cycles=int(valid.sum()),
               longest=max(map(len, chains(valid)), default=0), scheduled=n,
               complete=int(packets.sum()), used=len(index), supported=ready)
    if not len(index):
        return out
    slots = 4*index[:, None]+np.arange(4)
    q, p = np.moveaxis(np.angle(z[slots]), -1, 0)
    own = dict(fundamental=q[:, [0, 1, 3]], third=p[:, 1:], shape=p[:, 1:]-3*q[:, 1:])
    out["agreement"] = {key: np.cos(val[:, :, 0]-val[:, :, 1]).mean() for key, val in own.items()}
    out["median_error_deg"] = np.degrees(np.median(se[slots], axis=(0, 1, 2))).tolist()
    r = 2*q[:, 0]-3*q[:, 1]+q[:, 3]
    h3 = p[:, 1]-2*p[:, 2]+p[:, 3]
    h1 = 3*(q[:, 1]-2*q[:, 2]+q[:, 3])
    relative = p-3*q
    np.testing.assert_allclose(r-h3, -2*np.diff(q, n=3, axis=1)[:, 0]
                               - np.diff(relative[:, 1:], n=2, axis=1)[:, 0], atol=2.e-13)
    swap = np.searchsorted(index, shifted)
    for key, h in (("third", h3), ("clock", h1)):
        s, other = r-h, r-h[swap]
        cos = np.cos(s).mean(axis=0)
        lag = np.cos(other).mean(axis=0)
        out[key] = dict(**criteria(s), matched=cos.tolist(), shifted=lag.tolist(),
                        timing_gain=(cos-lag).tolist(), shifted_signs=criteria(other)["signs"],
                        rms_deg=np.degrees(np.mean(np.angle(np.exp(1j*s))**2)**.5))
    a = out["third"]
    out["candidate"] = (a["signs"] and min(a["timing_gain"]) >= .1 and
                        not a["shifted_signs"] and not out["clock"]["signs"]) if ready else None
    sign = np.array([1., -1.])[:, None, None]
    for key, delta in (("weak", DELTA), ("large", 2*DELTA)):
        methods = dict(third=r-h3, clock=r-h1, ideal=r)
        arrays = {name: correct(value[None]+4*delta*sign) for name, value in methods.items()}
        scores = {name: performance(v, n) for name, v in arrays.items()}
        scores["gain"] = scores["third"]["joint"]-scores["clock"]["joint"]
        if key == "weak":
            scores["useful"] = bool(scores["third"]["joint"] >= .90 and scores["gain"] >= .08) if ready else None
            scores["interval"] = confidence(index, arrays["third"], arrays["clock"])
            for name, pos, factor in (("third", 1, 3), ("clock", 0, 1)):
                # The shared waveform is fitted once using all available samples in slot 2.
                base = z[slots[:, 2], :, pos]
                dz = common[slots[:, 2], pos][None, :, None]*np.expm1(1j*factor*sign*2*delta/3)
                step = np.angle((base[None]+dz)*base[None].conj())
                injected = methods[name][None]+(6/factor)*step
                scores["waveform_"+name] = performance(correct(injected), n)
        out[key] = scores
    return out


def summarize(arrays):
    results = {}
    for key in SOURCES:
        for mode in ("SAP", "PDCSAP"):
            prefix = f"{key}_{mode}_"
            data = {k[len(prefix):]: arrays[k] for k in arrays if k.startswith(prefix)}
            results[key+"_"+mode] = dict(exposures=int(data["count"].sum()),
                                         all=panel(data, False), strong=panel(data, True))
    return results


def save_or_check(name, obj):
    path = HERE / name
    if not path.exists():
        with path.open("xb") as f:
            f.write((json.dumps(obj, indent=2, allow_nan=False)+"\n").encode())
    if json.loads(path.read_bytes()) != obj:
        raise ValueError(f"Mismatch in {name}")


def main(stage, fetch):
    meta, arrays = extract(stage, fetch)
    save_or_check(stage+"_sources.json", meta)
    file = HERE / (stage+"_fits.npz")
    if not file.exists():
        np.savez_compressed(file, **arrays)
    with np.load(file, allow_pickle=False) as old:
        assert set(old) == set(arrays)
        for k, v in arrays.items():
            np.testing.assert_allclose(v, old[k], atol=1e-8, rtol=2e-8, equal_nan=True)
        result = summarize(old)
    save_or_check(stage+"_results.json", result)
    for name in SOURCES:
        a = result[name+"_SAP"]["all"]
        print(stage, name, a["used"], "/", a["scheduled"], "weak",
              a.get("weak", {}).get("third", {}).get("joint"), "candidate", a.get("candidate"))


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("stage", choices=list("ABC"))
    parser.add_argument("--fetch", action="store_true")
    args = parser.parse_args()
    main(args.stage, args.fetch)
