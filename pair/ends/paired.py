"""Measure both ends separately at the fixed times and on circular replays."""
import sys
from pathlib import Path
sys.dont_write_bytecode = True
HERE = Path(__file__).resolve().parent
OLD = HERE.parents[1] / "five/irregular"
sys.path.insert(0, str(OLD))
from study import CACHE, TARGET, inputs, fits, np, pd, load, verify
from controls import cases, path
from scipy.linalg import orth
from scipy.sparse import csr_matrix


def samples():
    name, digest, _ = next(inputs())
    yield TARGET, "c15", CACHE / name, digest, None
    tests = pd.read_csv(OLD / "extra_controls.csv")
    use = tests[tests.eligible & (tests.hd_uniform <= 12) & (tests.hd_outside >= 205)]
    assert len(use) == 9
    hashes = pd.read_csv(OLD / "extra_inputs.csv").set_index("url").sha256
    for name, run, planet, url in cases():
        if ((use.name == name) & (use.campaign == run)).any():
            yield name, run, path(url), hashes[url], planet


def data(file, planet):
    h, ii, x, _, _, _, info = load(file, planet, None)
    with fits.open(file) as hd:
        d, hdr = hd[1].data, hd[1].header
        col = int(info["col"] - hdr["1CRV5P"])
        start = int(info["first_row"] - hdr["2CRV5P"])
        cal = np.nan_to_num(d["FLUX"][ii].astype(float))
        raw = np.maximum(0, d["RAW_CNTS"][ii].astype(float))
        dt = hdr["TIMEDEL"]
        t = d["TIME"].astype(float)
    idx = np.arange(len(t))
    valid = np.isfinite(t)
    t = np.interp(idx, idx[valid], t[valid] - dt*idx[valid]) + dt*idx
    if planet is None:
        boxes = pd.read_csv(OLD.parents[1] / "smear/events.csv")
        distance = abs(t[:, None]-boxes.bkjd.to_numpy())-boxes.duration_hours.to_numpy()/48
        assert np.all((distance[h>0] < dt/2).sum(axis=1) == 1)
        group = distance.argmin(axis=1)
    else:
        orbit = np.rint((t - (planet.pl_tranmid-2454833))/planet.pl_orbper)
        group = np.searchsorted(np.unique(orbit[h>0]), orbit)
        group[h==0] = -1
    assert start > 0 and start+3 < cal.shape[1]
    wing = np.delete(cal, col, axis=2).reshape(len(ii), -1)
    nuisance = np.column_stack([x, wing / wing.sum(axis=1, keepdims=True)])
    q = orth(nuisance, rcond=1e-10)
    series = []
    for pixel in (cal, raw):
        p = -pixel[:, :, col] / np.median(pixel.sum((1, 2)))
        series.extend([p[:, :start].sum(axis=1), p[:, start+3:].sum(axis=1)])
    y = np.column_stack(series)
    y -= y.mean(axis=0)
    return h, ii, q, y, group


def project(h, ii, q, y, group):
    shift = np.r_[0, np.linspace(1, len(h)-1, 256).astype(int)]
    n = group.max()+1
    full = np.bincount(group[h > 0], weights=h[h > 0]**2)
    orig = (ii[None, :] - shift[:, None]) % len(h)
    pattern = h[orig]
    i, j = np.nonzero(pattern)
    w = csr_matrix((pattern[i, j], (n*i+group[orig[i, j]], j)), shape=(len(shift)*n, len(ii)))
    power = np.asarray(w.power(2).sum(axis=1)).reshape(-1,n)
    good = power >= .5 * full
    norm = np.where(good, power, np.nan)
    residual = y - q @ (q.T @ y)
    u = (w @ residual).reshape(len(shift), n, 4) / norm[:, :, None]
    # Add the full train, with the same nuisance fit as each measured end.
    proj = pattern - (pattern @ q) @ q.T
    recovered = np.bincount(n*i+group[orig[i,j]], weights=proj[i,j]*pattern[i,j],
                            minlength=len(shift)*n).reshape(-1,n) / norm
    return shift, good, u, recovered


def measures(z):
    count = np.isfinite(z[:, :, 0]).sum(axis=1)
    frac = (z > 0).all(axis=2).sum(axis=1)/count
    avg = np.nanmean(z, axis=1)
    low = np.nansum(np.sort(z, axis=1) * (np.arange(z.shape[1])[None,:,None] <
                       (count-3)[:,None,None]), axis=1) / (count-3)[:,None]
    return np.column_stack([frac, avg, low])


def test(actual, ref):
    ranks = (ref[None,:,:3] >= actual[:,None,:3]).mean(axis=1)
    passed = ((actual[:,0] >= .5) & (actual[:,1:] > 0).all(axis=1) & (ranks <= .01).all(axis=1))
    return ranks, passed


def run(name, campaign, file, digest, planet):
    verify(file, digest)
    shift, good, u, rec = project(*data(file, planet))
    if name == TARGET:
        assert good.shape[1] == 28
    count = good.sum(axis=1)
    valid = (count >= .75*count[0]) & (count >= (16 if planet is None else 5))
    label = dict(name=name, campaign=campaign)
    if not valid[0]:
        return dict(**label, n=count[0], shifts=0), None, None
    z = u[valid,:,:2]
    base = measures(z)
    cols = ["paired", "lower", "upper", "omit3_lower", "omit3_upper"]
    placebos = pd.DataFrame(base, columns=cols).assign(shift=shift[valid], n=count[valid], **label)
    rank, passed = test(base[:1], base)
    result = dict(**label, n=count[0], shifts=len(z)-1, **placebos.iloc[0][cols].to_dict(),
                  rank_pair=rank[0,0], rank_lower=rank[0,1], rank_upper=rank[0,2], passed=passed[0])
    events = pd.DataFrame(u[0], columns=["lower","upper","raw_lower","raw_upper"])
    events = events.assign(**label, event=np.arange(1,len(events)+1), usable=good[0])
    for end in ["lower","upper"]:
        events["omit_"+end] = (events[end].sum() - events[end])/(count[0]-1)
    for tag, factor in [("lower_only", [.7,0]), ("upper_only", [0,.7]), ("split", [.35,.35])]:
        sims = measures(z + rec[valid,:,None]*np.array(factor))
        _, hit = test(sims, base)
        placebos[tag] = np.where(shift[valid] != 0, hit.astype(int), -1)
        result[tag] = hit[1:].sum()
    result["sensitive"] = (result["split"] >= .8*result["shifts"] and
                           max(result["upper_only"],result["lower_only"]) <= .05*result["shifts"])
    return result, events, placebos


if __name__ == "__main__":
    records, events, shifts = zip(*(run(*case) for case in samples()))
    summary = pd.DataFrame(records)
    print(summary.round(4).to_string(index=False))
    for label, frame in [("summary",summary),("events",pd.concat(events)),("shifts",pd.concat(shifts))]:
        frame.to_csv(HERE / (label+".csv"), index=False, float_format="%.10g")
