"""Apply the frozen SSB pulse test and freeze sky positions for the ground reserve."""
from dataclasses import dataclass
import warnings

from astropy.io import fits
import numpy as np
import pandas as pd

from acquire import CACHE, ROOT, catalog


OFFSET = 18 * 60 * np.arange(-20, 21)
ZERO = len(OFFSET) // 2
SEED = 560057
THRESHOLD = 4
SCENARIOS = (0., .05, .10)


@dataclass
class Series:
    time: np.ndarray       # seconds past BTJD 2800
    counts: np.ndarray     # time x [PDCSAP, SAP]
    sigma: float           # PDCSAP scatter per cadence, in flux units


def load_series(path):
    with fits.open(path, memmap=False) as hd:
        d = hd[1].data
        t = (d["TIME"].astype(float) - 2800.) * 86400
        y = np.column_stack((d["PDCSAP_FLUX"], d["SAP_FLUX"])).astype(float)
        mask = (d["QUALITY"] == 0) & np.isfinite(t) & np.isfinite(y).all(1) & (y > 0).all(1)
        t, y = t[mask], y[mask]
        assert np.all(np.diff(t) > 0)
        delta = np.diff(y[:, 0])[np.diff(d["CADENCENO"][mask]) == 1]
        noise = 1.4826 * np.median(np.abs(delta - np.median(delta))) / np.sqrt(2)
        sigma = max(noise, np.nanmedian(d["PDCSAP_FLUX_ERR"][mask]))
        if not np.isfinite(sigma) or sigma <= 0:
            raise ValueError(f"No valid noise estimate for {path.name}")
    return Series(t, y, sigma)


def overlap(delta):
    """Fraction of a 120 s bin illuminated by a 180 s box, given midpoint offset."""
    return np.clip((150 - np.abs(delta)) / 120, 0, 1)


def fit(lc, times, injection=None):
    """Return [PDCSAP fraction, SAP fraction, PDCSAP z] and the two baselines."""
    t = np.ravel(times)
    centers = np.searchsorted(lc.time, t)
    ix = centers[:, None] + np.arange(-17, 17)
    valid = (ix >= 0) & (ix < len(lc.time))
    ix = ix.clip(0, len(lc.time)-1)
    dt = lc.time[ix] - t[:, None]
    y = lc.counts[ix]
    if injection is not None:
        pulse_time, amplitude = injection
        y = y + overlap(lc.time[ix] - pulse_time[:, None])[:, :, None] * amplitude[:, None, :]
    left = valid & (dt >= -1800) & (dt <= -360)
    right = valid & (dt >= 360) & (dt <= 1800)
    nl, nr = left.sum(1), right.sum(1)
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="All-NaN slice encountered")
        med = [np.nanmedian(np.where(side[:, :, None], y, np.nan), axis=1)
               for side in (left, right)]
    base = (med[0] + med[1]) / 2
    h = overlap(dt) * valid
    h1, h2 = h.sum(1), (h*h).sum(1)
    good = (nl >= 8) & (nr >= 8) & (120 * h1 >= 171)
    h2 = np.where(good, h2, np.nan)
    excess = (h[:, :, None] * (y - base[:, None, :])).sum(1) / (base * h2[:, None])
    # Include the common baseline term in the linear propagation. For independent
    # Gaussian errors a side median has asymptotic variance pi/2 times that of a mean.
    baseline_var = np.pi / 8 * (1 / nl.clip(1) + 1 / nr.clip(1))
    e = lc.sigma / base[:, 0] * np.sqrt(1/h2 + baseline_var * (excess[:, 0] + h1/h2)**2)
    values = np.column_stack((excess, excess[:, 0] / e))
    return values.reshape((*times.shape, 3)), base.reshape((*times.shape, 2))


def components(lc, t, swap, injection=None):
    primary, base = fit(lc, t, injection)
    other, _ = fit(lc, swap, injection)
    return np.concatenate((primary, other[..., :1]), axis=-1), base


def score(components):
    p, s, z, u = np.moveaxis(components, -1, 0)
    return np.minimum.reduce([z, 4*p/.03, 4*s/.015, 4*(p-u)/.015]).min(axis=1)


def design():
    nodes = pd.read_csv(ROOT / "positions.csv").set_index("node")
    pairs = pd.read_csv(ROOT / "pairs.csv").set_index("pair")
    ix = pairs.to_numpy()
    b = nodes.btjd.to_numpy()[ix]
    earth = nodes.obsjd.to_numpy()[ix]
    assert (np.floor(earth[:, 0]) == np.floor(earth[:, 1])).all()
    nights = np.floor(earth[:, 0]).astype(int)
    t = (b.mean(1) - 2800.) * 86400
    swap = (earth[:, ::-1] - earth) * 86400
    return nodes, pairs, nights, t, swap


def evaluate(nodes, pairs, t, swap):
    # Every occurrence of a star in a pair has its own common pulse centre.
    star = nodes.loc[pairs.to_numpy().ravel(), ["sector", "TICID"]].reset_index(drop=True)
    by_star = star.groupby(["sector", "TICID"]).indices
    obs = np.full((len(pairs), 2, len(OFFSET), 4), np.nan)
    injected = np.full((len(SCENARIOS) - 1, len(pairs), 2, 4), np.nan)
    arrival = t + np.random.default_rng(SEED + 1).uniform(-45, 45, len(pairs))
    for row, path, _ in catalog():
        key = (row.sector, row.TICID)
        a, b = np.divmod(by_star.pop(key), 2)
        lc = load_series(path)
        primary = t[a, None] + OFFSET[None, :]
        terrestrial = primary + swap[a, b, None]
        result, base = components(lc, primary, terrestrial)
        obs[a, b] = result
        for idx, amp in enumerate(SCENARIOS[1:]):
            inj = (arrival[a], amp * base[:, ZERO])
            injected[idx, a, b], _ = components(lc, primary[:, ZERO], terrestrial[:, ZERO], inj)
    assert not by_star
    return obs, injected


def randomization(scores, nights):
    """All stars on a night move together, preserving duplicate visits and clumps."""
    peaks = np.vstack([scores[nights == n].max(0) for n in np.unique(nights)])
    pick = np.random.default_rng(SEED).integers(len(OFFSET), size=(9999, len(peaks)))
    maxima = peaks[np.arange(len(peaks)), pick].max(1)
    observed = scores[:, ZERO].max()
    return maxima, (np.sum(maxima >= observed) + 1) / 10_000


def nominate(nodes, pairs, valid, values):
    order = np.where(valid)[0]
    order = order[np.argsort(-values[order], kind="stable")]
    seen_tic, seen_exp = set(), set()
    chosen = []
    for i in order:
        q = nodes.loc[pairs.loc[i].to_numpy()]
        if seen_tic.intersection(q.TICID) or seen_exp.intersection(q.expid):
            continue
        seen_tic.update(q.TICID)
        seen_exp.update(q.expid)
        chosen.append(int(i))
        if len(chosen) == 12:
            break
    return chosen


def main():
    nodes, pairs, nights, t, swap = design()
    obs, injected = evaluate(nodes, pairs, t, swap)
    scores = score(obs)
    valid = np.isfinite(scores).all(axis=1)
    np.savez_compressed(CACHE / "screen.npz", obs=obs, injected=injected, valid=valid, scores=scores)
    print("Paired central coverage:", np.isfinite(scores[:, ZERO]).sum())
    print("All 41 shifts:", valid.sum(), "nights:", len(set(nights[valid])))
    if not valid.any():
        raise RuntimeError("No complete windows. The test stops at the coverage gate.")
    maxima, rank = randomization(scores[valid], nights[valid])
    actual = scores[:, ZERO]
    print("Peak score, scan rank:", actual[valid].max(), rank)
    print("Control maxima percentiles (5, 50, 95):", np.percentile(maxima, [5, 50, 95]))
    for amp, x in zip(SCENARIOS, [obs[:, :, ZERO], *injected]):
        v = score(x)[valid]
        assert np.isfinite(v).all()
        print(f"Gate at {amp:g}: {(v >= THRESHOLD).sum()}/{len(v)}, median score {np.median(v):.3f}")
    selected = nominate(nodes, pairs, valid, actual)
    nominations = []
    for order, i in enumerate(selected, start=1):
        for side, node in enumerate(pairs.loc[i]):
            p, s, z, u = obs[i, side, ZERO]
            row = nodes.loc[node]
            nominations.append(dict(rank=order, pair=i, node=node, TICID=int(row.TICID),
                                    sector=int(row.sector), expid=int(row.expid), band=row.filtercode,
                                    center_btjd=t[i]/86400 + 2800, pdc=p, sap=s, z=z, swap=u,
                                    pair_score=actual[i], gate=actual[i] >= THRESHOLD,
                                    global_pass=(actual[i] >= THRESHOLD and
                                                 (1 + (maxima >= actual[i]).sum()) <= 500)))
    pd.DataFrame(nominations).to_csv(ROOT / "nominations.csv", index=False,
                                     lineterminator="\n", float_format="%.10g")


if __name__ == "__main__":
    main()
