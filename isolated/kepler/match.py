"""Frozen trigger selection, paired exposure tests, time offsets and injections."""

import ground
import numpy as np
import pandas as pd
import tess
from k2_archive import read
from k2_measure import CLASSES, MEASURED, classify, events
from sources import ROOT, save

ARMS = ["space19", "ground17", "ground19"]
KINDS = ["primary", "secondary", "vetoed"]
DEPTHS = [0, 0.03, 0.10, 0.30]
SHIFTS = np.r_[np.arange(-180, -4), 0, np.arange(5, 181)]
# Initial, response to unit fractional loss and minimum aperture check.
NAMES = [
    "n",
    "coverage",
    "depth",
    "score",
    "inner",
    "outer",
    "add",
    "add_score",
    "add_inner",
    "add_outer",
]


def palomar(x, step, obs):
    if obs is None:
        return np.array([], int), np.empty((0, len(NAMES)))
    times, loss, error = obs.T
    i, j = np.searchsorted(times, np.array([x - step / 2, x + step / 2]))
    matched = np.flatnonzero(i < j)
    start = i[matched]
    n = (j - i)[matched]
    width = max(n, default=0)
    if not width:
        return matched, np.empty((0, len(NAMES)))
    indices = start[:, None] + np.arange(width)
    use = indices < j[matched, None]
    idx = np.minimum(indices, len(loss) - 1)

    def mean(z):
        return np.where(use, z[idx], 0.0).sum(axis=1) / n

    minimum = np.min(np.where(use, loss[idx], np.inf), axis=1)
    return matched, np.column_stack(
        [
            n,
            np.full(len(n), np.nan),
            mean(loss),
            mean(loss / error),
            minimum,
            minimum,
            mean(1 - loss),
            mean((1 - loss) / error),
            1 - minimum,
            1 - minimum,
        ]
    )


def sector2(x, step, obs):
    if obs["n"] < 120:
        return np.array([], int), np.empty((0, len(NAMES)))
    i, dt = tess.overlaps(x, obs["s"], obs["t"], step)
    loss = obs["loss"][i]
    dt = np.where(np.isfinite(loss).all(axis=2), dt, 0)
    # Target corrections can produce sub-second overlaps of consecutive
    # FFIs. Both integrations exceed a K2 cadence, so clamp the union.
    fraction = np.minimum(1, dt.sum(axis=1) / step)
    m = np.flatnonzero(fraction >= 0.8)
    w = dt[m] / (obs["t"] - obs["s"])[i[m]]
    info = np.sum(w * w, axis=1)
    y = np.nan_to_num(loss[m])
    depth = np.einsum("ij,ijk->ik", w, y) / info[:, None]
    # Multiplicative injections in each FFI scale with its true overlap.
    gain = np.einsum("ij,ijk->ik", w * w, 1 - y) / info[:, None]
    scale = np.sqrt(info) / obs["sigma"]
    return m, np.column_stack(
        [
            (w > 0).sum(axis=1),
            fraction[m],
            depth[:, 1],
            depth[:, 1] * scale,
            depth[:, 0],
            depth[:, 2],
            gain[:, 1],
            gain[:, 1] * scale,
            gain[:, 0],
            gain[:, 2],
        ]
    )


def check(k, other, telescope, f=0):
    n, _, d, z, small, large, dd, dz, ds, dl = other.T
    independent = d + f * dd
    positive = ((small + f * ds) > 0) & ((large + f * dl) > 0)
    ok = (z + f * dz >= 5) & (independent >= 0.5 * k) & (independent <= 2 * k)
    if telescope:
        ok &= positive
    strong = ok & (telescope | ((n >= 2) & positive))
    return ok, strong


def choose(hit, loss, cad):
    where = np.flatnonzero(hit)
    if len(where) == 0:
        return -1, False
    i = where[np.argmax(loss[where])]
    return i, np.all(np.abs(cad[where] - cad[i]) <= 4)


def store(parts, key, **columns):
    parts[key].append({name: np.asarray(values) for name, values in columns.items()})


def combine(label, key, parts):
    rows = parts[key]
    if not rows:
        np.savez_compressed(ROOT / f"{label}_{key}.npz", epic=np.array([], np.int32))
        return
    arrays = {name: np.concatenate([row[name] for row in rows]) for name in rows[0]}
    np.savez_compressed(ROOT / f"{label}_{key}.npz", **arrays)


def run(label, external):
    space = label == "space19"
    find = sector2 if space else palomar
    stars = pd.read_csv(ROOT / f"{label}_stars.csv.gz")
    selected = stars[stars.selected]
    cadences = pd.read_csv(ROOT / f"{label}_cadences.csv")
    population, all_hits = np.zeros((2, 200000), int)
    population[cadences.cad] = cadences.n
    all_hits[cadences.cad] = cadences.hits
    parts = {"hits": [], "pairs": []}
    samples, peaks, windows, context = [], [], [], []
    offsets = np.zeros((len(KINDS), 3, len(SHIFTS), 3), int)
    for r in selected.itertuples():
        e = r.epic
        z = read(e)
        with np.load(MEASURED / f"{e}.npz") as raw:
            loss, base = raw["loss"], raw["base"]
        cad, q, time = (z[k] for k in ["cad", "quality", "time"])
        valid = np.isfinite(loss)
        threshold = max(0.03, 7 * r.sigma)
        hit = loss >= threshold
        peers = population[cad] - 1
        coincident = (peers >= 20) & (20 * (all_hits[cad] - hit) >= peers)
        assert np.count_nonzero(hit) == r.triggers
        raw_peak, isolated = choose(hit, loss, cad)
        assert isolated == r.isolated
        secondary, single = choose(hit & ~coincident, loss, cad)
        ok = isolated and not coincident[raw_peak]
        assert ok == r.test
        if ok:
            assert single and raw_peak == secondary
        store(
            parts,
            "hits",
            epic=np.full(hit.sum(), e, np.int32),
            cad=cad[hit],
            q=q[hit],
            time=time[hit],
            sap=z["sap"][hit],
            base=base[hit],
            loss=loss[hit],
        )
        obs = external.get(e)
        eligible = np.flatnonzero(valid)
        idx, other = find(time[valid], r.step, obs)
        i = eligible[idx]
        store(
            parts,
            "pairs",
            epic=np.full(len(i), e, np.int32),
            cad=cad[i],
            q=q[i],
            time=time[i],
            sap=z["sap"][i],
            base=base[i],
            loss=loss[i],
            **dict(zip(NAMES, other.T)),
        )
        passed, strong = check(loss[i], other, space)
        samples.append(
            {
                "epic": e,
                "valid": r.valid,
                "sampled": len(i),
                "hits": int(hit.sum()),
                "noncommon": int((hit & ~coincident).sum()),
                "observed_hits": int(hit[i].sum()),
                "observed_noncommon": int((hit[i] & ~coincident[i]).sum()),
                "all_pass": int((hit[i] & passed).sum()),
                "all_strong": int((hit[i] & strong).sum()),
                "filtered_peak": cad[secondary] if secondary >= 0 else -1,
                "filtered_isolated": single,
                "listed": r.listed,
            }
        )
        if space:
            # Same exposure for all 22 stars, including sub-threshold points.
            # Also show the comparison instrument at the adjacent box times.
            center = np.flatnonzero(cad == 168205).item()
            w = events(e, z, loss, center, radius=18).copy()
            w["sigma"] = r.sigma
            pos, ext = find(w.time.to_numpy(), r.step, obs)
            ext_values = np.full((len(w), 6), np.nan)
            ext_values[pos, :] = ext[:, :6]
            w[NAMES[:6]] = ext_values
            context.append(w)
        if not (isolated or single):
            continue
        centers = {}
        if isolated:
            centers[raw_peak] = ["primary" if ok else "vetoed"]
        if single:
            centers.setdefault(secondary, []).append("secondary")
        for center, kinds in centers.items():
            frame = events(e, z, loss, center)
            windows.append(frame.assign(center=cad[center]))
            m, y = find(time[center] + SHIFTS * r.step, r.step, obs)
            passed, confirmed = check(loss[center], y, space)
            group = int(classify(q[center]))
            for test in kinds:
                u = offsets[KINDS.index(test), group]
                u[m, 0] += 1
                u[m, 1] += passed
                u[m, 2] += confirmed
            observed = SHIFTS[m] == 0
            values = np.full(len(NAMES), np.nan)
            if observed.any():
                values = y[observed][0]
            peak = dict(
                arm=label,
                epic=e,
                cad=cad[center],
                time=time[center],
                q=q[center],
                quality=CLASSES[group],
                loss=loss[center],
                sigma=r.sigma,
                peers=peers[center],
                peer_hits=all_hits[cad[center]] - 1,
                primary="primary" in kinds,
                secondary="secondary" in kinds,
                vetoed="vetoed" in kinds,
                listed=r.listed,
                sampled=observed.any(),
                passed=passed[observed].any(),
                strong=confirmed[observed].any(),
                **dict(zip(NAMES[:6], values[:6])),
            )
            peak.update(
                shifted=int((~observed).sum()),
                shift_pass=int(passed[~observed].sum()),
                shift_strong=int(confirmed[~observed].sum()),
            )
            peaks.append(peak)
    for key in parts:
        combine(label, key, parts)
    if context:
        save(pd.concat(context), "coarse.csv.gz")
    if windows:
        save(pd.concat(windows), f"{label}_windows.csv.gz")
    elif (ROOT / f"{label}_windows.csv.gz").exists():
        (ROOT / f"{label}_windows.csv.gz").unlink()
    save(pd.DataFrame(samples), f"{label}_support.csv.gz")
    print(label, "stars", len(samples), "peaks", len(peaks), flush=True)
    records = [
        {
            "arm": label,
            "test": test,
            "quality": quality,
            "shift": shift,
            "sampled": n,
            "passed": p,
            "strong": s,
        }
        for ti, test in enumerate(KINDS)
        for qi, quality in enumerate(CLASSES)
        for shift, (n, p, s) in zip(SHIFTS, offsets[ti, qi])
    ]
    return peaks, records


def table(label, key):
    with np.load(ROOT / f"{label}_{key}.npz") as z:
        return pd.DataFrame({name: z[name] for name in z.files})


def trials(label):
    stars = pd.read_csv(ROOT / f"{label}_stars.csv.gz").query("selected").set_index("epic")
    cad = pd.read_csv(ROOT / f"{label}_cadences.csv").set_index("cad")
    pairs = table(label, "pairs")
    hits = table(label, "hits")
    if not len(pairs):
        return []

    def veto(d, trigger):
        rows = cad.loc[d.cad]
        n = rows.n.to_numpy() - 1
        count = rows.hits.to_numpy() - trigger
        return (n >= 20) & (20 * count >= n)

    reject = veto(hits, 1)
    group = classify(pairs.q)
    own = stars.loc[pairs.epic]
    threshold = np.maximum(0.03, 7 * own.sigma.to_numpy())
    loss = pairs.loss.to_numpy()
    common = veto(pairs, loss >= threshold)
    out = []
    for method, remove in [("primary", np.zeros(len(hits), bool)), ("secondary", reject)]:
        other = (
            hits[~remove]
            .groupby("epic")
            .agg(lo=("cad", "min"), hi=("cad", "max"), deep=("loss", "max"))
        )
        take = other.reindex(pairs.epic)
        c = pairs.cad.to_numpy()
        close = (take.lo.fillna(np.inf).to_numpy() >= c - 4) & (
            take.hi.fillna(-np.inf).to_numpy() <= c + 4
        )
        deepest = take.deep.fillna(-np.inf).to_numpy()
        for f in DEPTHS:
            k = loss + f * (1 - loss)
            trigger = k >= threshold
            as_peak = (k >= deepest) & close
            keep = trigger & as_peak & ~common
            passed, strong = check(k, pairs[NAMES].to_numpy(), label == "space19", f)
            for i, name in enumerate(CLASSES):
                mask = group == i
                out.append(
                    {
                        "arm": label,
                        "test": method,
                        "quality": name,
                        "depth": f,
                        "valid": stars[name + "_used"].sum(),
                        "sampled": mask.sum(),
                        "stars": pairs.loc[mask, "epic"].nunique(),
                        "trigger": (trigger & mask).sum(),
                        "selected": (keep & mask).sum(),
                        "independent": (mask & trigger & passed).sum(),
                        "recovered": (mask & keep & passed).sum(),
                        "strong": (mask & keep & strong).sum(),
                    }
                )
    return out


if __name__ == "__main__":
    space = dict(tess.data())
    other = {
        int(e): d[["bkjd", "loss", "noise"]].to_numpy() for e, d in ground.data().groupby("epic")
    }
    peaks, controls, sensitivity = [], [], []
    for name in ARMS:
        a, b = run(name, space if name == "space19" else other)
        peaks.extend(a)
        controls.extend(b)
        sensitivity.extend(trials(name))
    save(pd.DataFrame(peaks), "events.csv")
    save(pd.DataFrame(controls), "offsets.csv.gz")
    save(pd.DataFrame(sensitivity), "injections.csv")
    for test in KINDS:
        d = pd.DataFrame(peaks)
        print(
            test,
            d[d[test]]
            .groupby(["arm", "quality"])[["sampled", "passed", "strong", "shifted", "shift_pass"]]
            .sum(),
        )
