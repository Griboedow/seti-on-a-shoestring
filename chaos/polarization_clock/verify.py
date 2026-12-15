"""Offline reproduction of data decisions, calibration checks and simulation summaries."""
import argparse
from concurrent.futures import ProcessPoolExecutor
import numpy as np
import calibrated
import diagnostics
from voltage import BLOCK, FILES, HERE, FS, spans, fetch, records, url
from reduction import STEP, LENGTH, extract, stokes
from receiver import evaluate, score, weights
from simulate import ARMS, REPS, TRUTH, WIDTHS, RM, scene, summary, trial
from study import locked


def check(row, actual):
    for k, v in actual.items():
        if isinstance(v, (float, np.floating)):
            np.testing.assert_allclose(float(row[k]), v, rtol=2.e-6, atol=1.e-7, err_msg=k)
        else:
            assert str(row[k]) == str(v), (k, row[k], v)


def check_table(rows, actual):
    for recorded, new in zip(rows, actual, strict=True):
        assert recorded.keys() == new.keys()
        check(recorded, new)


def provenance(raw):
    jobs = [job for key in FILES for job in spans(key)]
    ranges = records('ranges.csv')
    assert len(ranges) == len(jobs) == 458
    assert sum(int(x['bytes']) for x in ranges) == 146860544
    assert sum(int(x['bytes']) for x in ranges if x['pulse'] != '11A') == 117487104
    bounds = {}
    for row, (key, b, channel, offset, n) in zip(ranges, jobs, strict=True):
        start = b % 128 * BLOCK + offset
        assert 0 <= offset < offset+n <= BLOCK
        check(row, dict(pulse=key, block=b, channel=channel, start=start, bytes=n))
        assert len(bytes.fromhex(row['sha256'])) == 32
        bounds.setdefault(url(key, b), []).append((start, start+n))
    for intervals in bounds.values():
        ordered = sorted(intervals)
        assert all(b <= c for (_, b), (c, _) in zip(ordered, ordered[1:]))
    check_table(records('files.csv'), [
        dict(pulse=k, number=i, node=node, mid_mhz=mid, start_s=st, arrival_s=t,
             global_block=b, source=url(k, b))
        for k, (i, node, mid, st, t) in FILES.items() for b in sorted({x[1] for x in spans(k)})])
    if raw:
        for key in FILES:
            check_table([r for r in ranges if r['pulse'] == key], fetch(key, offline=True)[0])


def science(raw):
    plan = locked()
    profiles = records('profiles.csv')
    results = records('scores.csv')
    check(profiles[0], plan['meta'])
    check(results[0], plan['forecast'])
    assert [r['pulse'] for r in profiles] == list(FILES)
    np.testing.assert_allclose(stokes(np.array([[1, -1j], [1, 1j], [1, 1], [1, 0]])),
                               [[2, 0, 0, 2], [2, 0, 0, -2], [2, 0, 2, 0], [1, 1, 0, 0]])
    chosen = None
    covered = []
    rng = np.random.default_rng(4137)
    for j, (meta, row) in enumerate(zip(profiles, results, strict=True)):
        key = meta['pulse']
        with np.load(HERE / (key+'.npz'), allow_pickle=False) as f:
            on, samples, signs = f['on'], f['samples'], f['signs']
        assert on.shape == (2, 14, LENGTH, 4) and samples.shape == (48,)
        assert np.isfinite(on).all() and np.isfinite(samples).all()
        if raw:
            actual, reduced, off = extract(key)
            check(meta, actual)
            np.testing.assert_allclose(on, reduced, rtol=2e-5, atol=2e-5)
            np.testing.assert_allclose(samples, [score(x[1], weights(on[0]), signs) for x in off],
                                       rtol=2e-5, atol=2e-5)
        for k in ('z_A', 'z_B'):
            meta[k] = float(meta[k])
        outcome, _, seq = evaluate(on, meta, chosen, 1830+j, samples=samples)
        chosen = outcome['width']
        check(row, outcome)
        np.testing.assert_array_equal(signs*signs[0], seq*seq[0])
        assert chosen == 8 and not outcome['passes'] and outcome['changes'] == 0
        if outcome['covered']:
            covered.append(key)
            assert outcome['effective'] < 8 and outcome['Z_B'] <= 0
        # Independently change the basis (including handedness) of every channel in B.
        q, _ = np.linalg.qr(rng.normal(size=(14, 3, 3)))
        q[0, :, 0] *= -1
        rotated = on[1].copy()
        rotated[:, :, 1:] = on[1, :, :, 1:] @ q
        np.testing.assert_allclose(score(rotated, weights(on[0]), -seq), outcome['Z_B'], atol=1e-8)
    assert covered == ['11A', '11O', '11Q', '12B']
    diagnostic = diagnostics.rows()
    check_table(records('diagnostics.csv'), diagnostic)
    for row in diagnostic:
        if row['pulse'] in covered:
            assert row['Z_B'] <= 0
            assert row['min_weight'] < (.0258 if row['frames'] == 1 else .0129)
            if row['frames'] in (3, 4):
                assert row['effective'] >= 8
    print('Locked receiver reproduced. Three of four fresh pulses passed the power cut, zero passed all tests.')


def archive(raw):
    checks = records('archive_check.csv')
    archive_ranges = records('archive_ranges.csv')
    assert len(archive_ranges) == 25 and sum(int(x['bytes']) for x in archive_ranges) == 48506880
    with np.load(HERE / 'archive.npz', allow_pickle=False) as f:
        for meta, row in zip(records('profiles.csv'), checks, strict=True):
            key = meta['pulse']
            s, ctrl, span = f[key], f[key+'_off'], f[key+'_span']
            assert s.shape == (5, 448)
            check(row, dict(pulse=key, **calibrated.rotation(s, ctrl)))
            phase = np.exp(-2j*RM*(299.792458/s[0])**2)
            np.testing.assert_allclose(span.mean(axis=1),
                                       [s[1].sum(), ((s[2]+1j*s[3])*phase).sum()], atol=1e-6)
            assert span.shape == (2, round(STEP*LENGTH/FS*1e6/float(row['bin_us'])))
            assert .88 < float(row['forward']) < 1.07 and float(row['opposite']) < .212
            if raw:
                entries, raw_s, raw_ctrl, raw_span, fields = calibrated.read_product(meta, offline=True)
                check_table([x for x in archive_ranges if x['pulse'] == key], entries)
                check(row, fields)
                for a, b in zip((s, ctrl, span), (raw_s, raw_ctrl, raw_span)):
                    np.testing.assert_allclose(a, b, atol=1e-6)
    print('Calibrated archive profiles and both Faraday signs reproduced.')


def simulations(all_trials):
    data = records('trials.csv')
    jobs = [(i, arm) for i in range(REPS) for arm in ARMS]
    for (i, arm), row in zip(jobs, data, strict=True):
        width = WIDTHS[i % len(WIDTHS)]
        passed = int(row['11A']) == 1 and sum(int(row[k]) for k in list(FILES)[1:]) >= 2
        recovered = passed and arm in TRUTH and int(row['selected']) == width
        check(row, dict(arm=arm, trial=i, scale=width, joint=int(passed), recovered=int(recovered)))
        assert 0 <= 2*int(row['errors']) <= int(row['bits'])
        if not recovered:
            assert int(row['bits']) == 0
    agg = summary(data)
    check_table(records('sensitivity.csv'), agg)
    assert [r['joint'] for r in agg if not r['width']] == [39,39,39,43,40,0,4,0,0,12,40,37,39]
    for arm in ('gaussian', 'arcsine', 'chaos'):
        assert [r['recovered'] for r in agg if r['arm'] == arm and r['width']] == [20,19,0,0]
    for key in FILES:
        x, _ = scene(key, 0, 'gaussian')
        y, _ = scene(key, 0, 'exchange')
        np.testing.assert_allclose(x, y, atol=1e-12)
    if all_trials:
        with ProcessPoolExecutor(max_workers=2) as pool:
            check_table(data, pool.map(trial, jobs, chunksize=8))
    else:
        indices = [(j%4)*len(ARMS)+j for j in range(len(ARMS))]
        check_table([data[i] for i in indices], (trial(jobs[i]) for i in indices))
    print('Recomputed 1,040 trial decisions and summaries. Replayed',
          len(jobs) if all_trials else len(indices), 'simulated five-burst realizations.')


if __name__ == '__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--raw', action='store_true', help='also read cached GUPPI and PSRFITS ranges')
    parser.add_argument('--all-trials', action='store_true', help='synthesize every trial again')
    args = parser.parse_args()
    provenance(args.raw)
    science(args.raw)
    archive(args.raw)
    simulations(args.all_trials)
