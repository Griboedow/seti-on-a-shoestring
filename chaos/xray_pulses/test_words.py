"""Look for framed four-spin words, then measure conditional sensitivity."""
import sys
import numpy as np
import pandas as pd
from archive import HERE, FROZEN, pin, selected, save

W = np.array([1., -1., -1., 1.])
NSIM, NNULL = 32, 399
DEPTHS = (.02, .05, .1, .2, .4)


def read(stage):
    sample = selected(stage)
    table = pd.read_csv(HERE/(stage+"_blocks.csv"))
    counts = np.load(HERE/(stage+"_pulses.npz"))["pulses"].astype(np.int64)
    peak, far = counts[:, :, 2:6].sum(2), counts[:, :, 10:14].sum(2)
    three = np.stack((peak, far, counts.sum(2)-peak-far), axis=2)
    for row in sample.itertuples():
        good = table[(table.obsid == row.obsid) & (table.usable == 1)]
        yield row, [three[b.offset:b.offset+b.spins] for b in good.itertuples()]


def streams(x):
    # Batch, spin, detector half, phase region. The secondary ratio omits the peak.
    a, b, c = np.moveaxis(x, -1, 0)
    y = np.log(a+.5)-np.log(b+c+.5)
    control = np.log(b[..., 1]+.5)-np.log(c[..., 1]+.5)
    return np.dstack((y, control))


def frame(y, k, n):
    f = y[:, k:k+n*4].reshape(len(y), n, 4, -1)
    symbol = np.einsum("bnfc,f->bnc", f, W)/4
    energy = ((f-f.mean(2, keepdims=True))**2).mean(2).sum(1)
    return (symbol**2).sum(1)/np.maximum(energy, 1.e-16), symbol


def block_score(y):
    n = (y.shape[1]-3)//4
    scores, vals = zip(*(frame(y, k, n) for k in range(4)))
    q = np.stack(scores, axis=1)
    chosen = q[:, :, 0].argmax(1)
    i = np.arange(len(y))
    signs = np.stack(vals, axis=1)[i, chosen] > 0
    q_even, q_odd = q[i, chosen, 0], q[i, chosen, 1]
    q[i, chosen, 1] = -1
    pos = signs[:, :, 1].mean(1)
    switch = (signs[:, :-1, 1] != signs[:, 1:, 1]).mean(1)
    agreement = (signs[:, :, 0] == signs[:, :, 1]).mean(1)
    a = np.column_stack((q_even, q_odd, q[:, :, 1].max(1), q[:, :, 2].max(1),
                         agreement, pos, switch, abs(2*pos-1)))
    return a, n, chosen


def evaluate(rows):
    a, n, _ = zip(*rows)
    df = pd.DataFrame(np.average(a, axis=0, weights=n), columns=[
        "even", "odd", "other", "antipode", "agree", "positive", "switch", "imbalance"])
    df["words"] = sum(n)
    df["passes"] = ((df.words >= 64) & (df.odd >= .50) & (df.odd-df.other >= .05)
                    & (df.odd-df.antipode >= .05) & (df.agree >= .70)
                    & df.positive.between(.25, .75) & df.switch.between(.25, .75)
                    & (df.imbalance <= .50)).astype(int)
    return df


def observed(row, blocks):
    if not blocks:
        return dict(name=row.name, obsid=row.obsid, blocks=0, spins=0, words=0, passes=0)
    raw = np.concatenate(blocks)
    score = evaluate([block_score(streams(x[None])) for x in blocks]).iloc[0].to_dict()
    return dict(name=row.name, obsid=row.obsid, blocks=len(blocks), spins=len(raw),
                photons=int(raw.sum()), peak_share=raw[:, :, 0].sum()/raw.sum(), **score)


def phase_null(y, rng):
    # One common random phase per frequency, preserving all three cross spectra.
    spectrum = np.fft.rfft(y, axis=1)
    angle = rng.uniform(-np.pi, np.pi, (NNULL, spectrum.shape[1], 1))
    angle[:, 0] = 0
    if y.shape[1] % 2 == 0:
        angle[:, -1] = rng.integers(2, size=(NNULL, 1))*np.pi
    return np.fft.irfft(spectrum*np.exp(1j*angle), n=y.shape[1], axis=1)


def nulls(row, blocks):
    rng = np.random.default_rng(row.obsid)
    fourier, perm = [], []
    for x in blocks:
        y = streams(x[None])
        fourier.append(block_score(phase_null(y, rng)))
        shuffled = rng.permuted(np.broadcast_to(np.arange(len(x)), (NNULL, len(x))), axis=1)
        perm.append(block_score(y[0, shuffled]))
    return {"phase": evaluate(fourier), "shuffle": evaluate(perm)}


def simulate(x, depth, kind, rng):
    # Offset is unknown to the blind detector. Edge spins also carry the word.
    n = (len(x)-3)//4
    r = rng.integers(4, size=NSIM)
    j = np.arange(len(x))[None, :] - r[:, None]
    order = np.arange(NSIM)[:, None]
    bits = 2*rng.integers(2, size=(NSIM, n+4))-1
    if kind == "clock":
        bits[:] = 1
    if kind == "alternate":
        bits[:] = 1-2*(np.arange(n+4) % 2)
    dim = bits[order, 1+j//4]*W[j%4] < 0
    original = np.broadcast_to(x, (NSIM, *x.shape))
    copy = original.copy()
    if kind == "stationary":
        copy = rng.poisson(x.mean(axis=0), size=copy.shape)
        original = copy.copy()
    if kind == "template":
        # Fix each detector group's photon count per spin and redraw phase region.
        totals = original.sum(3)
        p = x.sum(axis=0)/x.sum(axis=(0, 2))[:, None]
        copy[..., 0] = rng.binomial(totals, p[:, 0])
        copy[..., 1] = rng.binomial(totals-copy[..., 0], p[:, 1]/(1-p[:, 0]))
        copy[..., 2] = totals-copy[..., 0]-copy[..., 1]
    cost = depth*(x[:, :, 0].sum()/x.sum())
    if kind == "broad":
        copy -= rng.binomial(copy, cost*dim[:, :, None, None])
    else:
        copy[..., 0] -= rng.binomial(copy[..., 0], depth*dim[:, :, None])
    a, n, chosen = block_score(streams(copy))
    # Oracle frame, pooled detectors. Compare exactly the same injected counts.
    total, peak = copy.sum((2, 3)), copy[..., 0].sum(2)
    readouts = np.stack((np.log(peak+.5)-np.log(total-peak+.5),
                         np.log(peak+.5), np.log(total+.5)), axis=2)
    code = readouts[order, r[:, None]+np.arange(4*n)].reshape(NSIM, n, 4, 3)
    pred = np.einsum("bnfc,f->bnc", code, W)
    truth = bits[:, 1:n+1, None]
    errors = ((pred*truth < 0)+.5*(pred == 0)).mean(axis=1)
    aux = np.column_stack((chosen == r, errors,
                            (original-copy).sum((1, 2, 3))/x.sum(), np.full(NSIM, .5*cost)))
    return (a, n, chosen), aux


def injections(row, blocks):
    rng = np.random.default_rng(row.obsid+1)
    output = []
    for kind in ("peak", "broad", "template", "stationary", "clock", "alternate"):
        for depth in DEPTHS if kind in ("peak", "broad", "template", "stationary") else (.4,):
            scores, stats = zip(*(simulate(x, depth, kind, rng) for x in blocks))
            table = evaluate(scores)
            results = np.average(stats, axis=0, weights=[s[1] for s in scores])
            summary = dict(zip(["frame_accuracy", "ratio_ber", "peak_ber", "total_ber",
                                "observed_loss", "expected_loss"], results.mean(0)))
            output.append(dict(name=row.name, obsid=row.obsid, kind=kind, depth=depth,
                               draws=NSIM, words=int(table.words.iloc[0]), passing=int(table.passes.sum()),
                               odd_mean=table.odd.mean(), odd_p10=table.odd.quantile(.1), **summary))
    return output


def stage_frame(stage):
    return pd.DataFrame([observed(r, b) for r, b in read(stage)])


def validation():
    simulations, targets, checks = [], {}, []
    for stage in "BCD":
        for row, blocks in read(stage):
            found = observed(row, blocks)
            if not blocks:
                targets.setdefault(row.name, []).append((found, None))
                continue
            sims = nulls(row, blocks)
            targets.setdefault(row.name, []).append((found, sims))
            simulations.extend(injections(row, blocks))
            for method, df in sims.items():
                checks.append(dict(name=row.name, obsid=row.obsid, method=method, draws=NNULL,
                                   odd=found["odd"], median=df.odd.median(), p99=df.odd.quantile(.99),
                                   greater=int((df.odd >= found["odd"]).sum()), passing=int(df.passes.sum())))
    omnibus = []
    for method in ("phase", "shuffle"):
        valid = {s: rows for s, rows in targets.items() if all(obs["words"] >= 64 for obs, _ in rows)}
        if not valid:
            continue
        minima = {s: np.minimum.reduce([null[method].odd.to_numpy() for _, null in rows])
                  for s, rows in valid.items()}
        maximum = np.maximum.reduce(list(minima.values()))
        for s, rows in valid.items():
            value = min(obs["odd"] for obs, _ in rows)
            p = (1+np.sum(maximum >= value))/(1+NNULL)
            all_pass = int(all(obs["passes"] for obs, _ in rows))
            omnibus.append(dict(name=s, method=method, visits=len(rows), eligible_stars=len(valid),
                                min_odd=value, calibrated_p=p, all_pass=all_pass,
                                candidate=int(all_pass and p <= .01)))
    return {"injections": pd.DataFrame(simulations), "controls": pd.DataFrame(checks),
            "omnibus": pd.DataFrame(omnibus)}


if __name__ == "__main__":
    stages = sys.argv[1:]
    assert stages in (["A"], ["B", "C", "D"])
    for stage in stages:
        scores = stage_frame(stage)
        save(stage+"_scores", scores)
        print(scores.round(4).to_string(index=False), flush=True)
    if stages == ["A"]:
        pin("lock.json", FROZEN, True)
    else:
        for name, result in validation().items():
            save(name, result)
        print(result.round(4).to_string(index=False))


