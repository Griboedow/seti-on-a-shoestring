"""A nonlinear lens-angle clock, fitted before maximum at one site and tested after it at two."""
from collections import defaultdict
from pathlib import Path
import io
import re
import sys
import tarfile

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent
SCR = ROOT.parent / 'scratch/gain'
OFFSETS = {'C': -4., 'S': 2., 'A': 10.}
FREQUENCY = 96 / (2*np.pi)
PHASE = np.arange(40) / 40
DRAWS = 19999


def illumination(cycles, phase):
    return abs((cycles-phase+.5) % 1 - .5) <= .125


def load(r, late):
    """Read only the assigned observing sites."""
    allowed = 'AS' if late else 'C'
    n_total, good, blocks = 0, 0, []
    with tarfile.open(SCR / f'{r.code}.tar.gz') as archive:
        for member in archive:
            m = re.fullmatch(r'KMT([ACS])\d+_I\.pysis', Path(member.name).name)
            if not m or m[1] not in allowed or not member.size:
                continue
            site = m[1]
            data = archive.extractfile(member).read()
            if not data.strip().split(b'\n')[1:]:
                continue
            a = np.loadtxt(io.BytesIO(data), usecols=(0, 3, 4, 5, 7), ndmin=2)
            t, mag, error, width, secz = a.T
            z = (t - (2400000 + r.t0))/r.ts
            window = (abs(np.arctan(z)) <= np.deg2rad(65)) & ((z > 0) if late else (z < 0))
            n_total += int(window.sum())
            ok = window & (mag >= 9) & (mag <= 26) & (error > 0) & (error <= .15)
            ok &= (width > 0) & (width <= 9) & (secz >= 1.) & (secz <= 2.5)
            good += int(ok.sum())
            nights = np.floor(t + OFFSETS[site]/24.)
            for day in np.unique(nights[ok]):
                use = ok & (nights == day)
                if use.sum() >= 8:
                    blocks.append(((site, int(day)), z[use], mag[use], error[use]))
    return dict(raw=n_total, good=good, fields=len(blocks)), blocks


def field_scores(z, mag, error, u0, uniform=False, injection=None):
    """Simultaneously fit all 40 trial origins within one field-night."""
    f = 10.**(-.4*(mag - np.median(mag)))
    w = 1/(f*.4*np.log(10)*np.maximum(error, .003))
    angle = np.arctan(z)
    u = u0 / np.cos(angle)
    gain = (u*u+2)/(u*np.sqrt(u*u+4))
    if injection is not None:
        phase, strength, factor = injection
        f *= 1 + strength * illumination(FREQUENCY*np.arctan(z/factor), phase)
    cycles = FREQUENCY * (z if uniform else angle)
    on = illumination(cycles[:, None], PHASE)
    trial = on * (gain*w)[:, None]
    design = np.column_stack([np.ones(len(z)), z-z.mean(), gain]) * w[:, None]
    # The lens term can be nearly linear for short nights.
    projector = np.linalg.pinv(design, rcond=1e-11)
    y = w*f
    signal = y - design @ (projector @ y)
    h = trial - design @ (projector @ trial)
    norm = np.linalg.norm(h, axis=0)
    valid = (on.sum(axis=0) >= 2) & ((~on).sum(axis=0) >= 2)
    valid &= (norm > 0) & (norm >= .1*np.linalg.norm(trial, axis=0))
    scale = max(1., np.sqrt(np.mean(signal**2)))
    scores = np.full(len(PHASE), np.nan)
    scores[valid] = np.clip((signal @ h[:, valid])/norm[valid]/scale, -4., 4.)
    return scores


def night_scores(r, blocks, **kwargs):
    # Combine overlapping fields at one telescope before randomizing its nights.
    nights = defaultdict(list)
    for key, z, mag, error in blocks:
        scores = field_scores(z, mag, error, r.u, **kwargs)
        if np.isfinite(scores).any():
            nights[key].append(scores)
    values = []
    for key, fields in sorted(nights.items()):
        n = np.isfinite(fields).sum(axis=0)
        values.append(np.nansum(fields, axis=0)/np.where(n > 0, n, np.nan))
    return sorted(nights), np.array(values).reshape(-1, len(PHASE))


def scores(grid):
    n = np.isfinite(grid).sum(axis=0)
    positive = (grid > 0).sum(axis=0)
    return n, positive, np.nansum(grid, axis=0)/np.sqrt(np.maximum(n, 1))


def choose(grid):
    n, positive, values = scores(grid)
    ok = (n >= 4) & (3*positive >= 2*n)
    if not ok.any():
        return dict(origin=-1, n=int(n.max()), positive=0, score=np.nan)
    j = np.argmax(np.where(ok, values, -np.inf))
    return dict(origin=int(j), n=n[j], positive=positive[j], score=values[j])


def validate(keys, grid, j, seed):
    n, positive, values = scores(grid)
    rng = np.random.default_rng(seed)
    draws = rng.integers(len(PHASE), size=(len(grid), DRAWS))
    null = scores(grid[np.arange(len(grid))[:, None], draws])[2]
    rank = (1 + np.sum(null >= values[j] - 1e-10))/(DRAWS+1)
    sites = np.array([s for s, _ in keys], dtype=str)
    aus, sa = [np.nansum(grid[sites == s, j]) for s in 'AS']
    ok = n[j] >= 4 and 3*positive[j] >= 2*n[j] and min(aus, sa) > 0 and rank <= .005
    return dict(n=int(n[j]), positive=int(positive[j]), score=values[j], australia=aus,
                south_africa=sa, rank=rank, passed=bool(ok))


def injected(r, train, late, candidates, limit):
    code = int(r.code[2:])
    actual = int(np.random.default_rng(code).integers(len(PHASE)))
    for strength in (.03, .10):
        for factor in (1., 1.01):
            trial = (PHASE[actual], strength, factor)
            _, grid = night_scores(r, train, injection=trial)
            pick = choose(grid)
            ahead = sum(k != r.event and s >= pick['score'] for k, s in candidates.items())
            j = pick['origin']
            nominated = j >= 0 and ahead < limit
            near = j >= 0 and illumination(PHASE[j], PHASE[actual])
            kept = False
            if nominated and near:
                keys, other = night_scores(r, late, injection=trial)
                kept = validate(keys, other, j, code)['passed']
            yield dict(event=r.event, strength=strength, factor=factor,
                       nominated=nominated, near=near and nominated, recovered=kept)


def run(test=False, remaining=False):
    output = ROOT / "more" if remaining else ROOT
    limit = 3 if remaining else 6
    all_events = pd.read_csv(ROOT / 'selection.csv')
    meta = all_events.iloc[130:] if remaining else all_events.iloc[:130]
    files = pd.read_csv(output / 'files.csv')
    assert set(meta.code+'.tar.gz') == set(files.loc[files.local.str.endswith('tar.gz'), 'local'])
    reports = []
    training = {}
    for r in meta.itertuples():
        counts, blocks = load(r, False)
        _, grid = night_scores(r, blocks)
        reports.append(dict(event=r.event, **counts, **choose(grid)))
        if test:
            training[r.event] = blocks
    early = pd.DataFrame(reports)
    ordered = early.dropna(subset=['score']).sort_values(['score', 'event'], ascending=[False, True])
    top = ordered.head(limit)
    print('Training', len(early), '>=4 nights', int((early.n >= 4).sum()), 'eligible', len(ordered))
    print(top.to_string(index=False), flush=True)
    path = output / 'predictions.csv'
    snapshot = top.to_csv(index=False, float_format='%.10g')
    if not test:
        early.to_csv(output / 'early.csv', index=False, float_format='%.10g')
        path.write_text(snapshot)
        return
    assert path.read_text() == snapshot
    candidates = ordered.set_index('event').score.to_dict()
    checks, additions = [], []
    for r in meta.itertuples():
        counts, later = load(r, True)
        if r.event in set(top.event):
            j = top.loc[top.event == r.event, 'origin'].iloc[0]
            key, grid = night_scores(r, later)
            y = validate(key, grid, j, int(r.code[2:]))
            control = night_scores(r, later, uniform=True)[1]
            checks.append(dict(event=r.event, **counts, **y, time_score=scores(control)[2][j]))
        additions.extend(injected(r, training[r.event], later, candidates, limit))
    checks = pd.DataFrame(checks)
    print(checks.to_string(index=False))
    checks.to_csv(output/'checks.csv', index=False, float_format='%.10g')
    a = pd.DataFrame(additions)
    if remaining:
        a.to_csv(output/'insertions.csv', index=False)
    result = a.groupby(['strength', 'factor']).agg(events=('event', 'size'),
        nominated=('nominated', 'sum'), near=('near', 'sum'), recovered=('recovered', 'sum'))
    result.to_csv(output/'recovery.csv')
    print(result)


if __name__ == '__main__':
    run('--validate' in sys.argv, '--remaining' in sys.argv)
