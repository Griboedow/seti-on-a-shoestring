"""Verify the public records and the decision rule without fetching any data."""
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parent


def table(name):
    return pd.read_csv(ROOT / (name + '.csv'))


def run():
    a = table('archive_index')
    s = table('source_check')
    c = table('coordinates')
    assert len(a) == len(s) == len(c) == 48
    assert a.url.nunique() == 36 and a.source.nunique() == 23
    for frame in [a, s, c]:
        assert not frame.duplicated(['candidate', 'scan']).any()
        assert frame.source.equals(a.source)
        assert frame.candidate.equals(a.candidate) and frame.scan.equals(a.scan)
    assert s.source.equals(a.source) and (s.ntime == 16).all()
    assert (s.scan == s.best_scan).all() and (s.time_row == s.best_row).all()
    assert (s.identical_bins == 4096).all() and s.runner_up_bins.max() <= 1
    assert s.sha256_raw.equals(s.sha256_cutout)
    assert s.filter(regex='_error_').abs().max().max() == 0
    assert (s.delta_low_bins - 1).abs().max() < 1e-6 and s.delta_high_bins.abs().max() < 1e-6
    assert c.gap_s.min() > 57 and c.gap_s.max() < 133
    assert c.corrected_error_arcsec.max() < 1.43 and c.api_delta_arcsec.max() < 1e-4
    assert (c.h5_dec_deg < 0).sum() == 21
    assert c[c.scan % 2 == 1].separation_deg.min() > 2.87
    assert c[c.scan % 2 == 0].separation_deg.max() < .01
    m = table('mlc6_off')
    assert (m.identical_bins == 4096).all() and m.sha256_raw.equals(m.sha256_cutout)
    assert m.sha256_raw.nunique() == 48 and len(m) == 48
    assert np.array_equal(m.scan, np.repeat([1, 3, 5], 16))
    assert np.array_equal(m.time_row, np.tile(np.arange(16), 3))
    shared = m.merge(s[s.candidate == 'mlc6'], on=['source', 'scan', 'time_row', 'sha256_raw'])
    assert len(shared) == 3

    f = table('on_fits')
    assert len(f) == 24 and (f.drift_Hz_s * f.published_Hz_s < 0).all()
    r = table('row_scores')
    v = table('verdicts')
    p = table('local_profiles')
    assert len(r) == 384 and len(v) == 32 and len(p) == 121 * 32
    for rec in v.itertuples():
        scans = {'first': [1], 'second': [3], 'both': [1, 3], 'last': [5]}[rec.test]
        z = r[(r.candidate == rec.candidate) & r.scan.isin(scans)].rank_score.to_numpy()
        assert len(z) == rec.n_rows
        assert abs(z.sum() / np.sqrt(len(z)) - rec.score) < 1e-9
        assert (z.reshape(-1, 4).sum(axis=1) > 0).mean() == rec.positive_blocks
        center = p[(p.candidate == rec.candidate) & (p.test == rec.test) & (p.offset == 0)]
        assert abs(center.score.item() - rec.score) < 1e-9
        assert abs(rec.rank / rec.n_offsets - rec.p_frequency) < 1e-9
        adj = min(1., 24 * max(rec.p_frequency, rec.p_blocks))
        assert abs(adj - rec.family_adjusted) < 1e-9
        assert rec.passed == (rec.test != 'last' and adj < .05 and rec.positive_blocks >= .75)
    pooled = v[v.test == 'both']
    assert pooled[pooled.passed].candidate.tolist() == ['mlc' + str(i) for i in range(3, 9)]
    assert (pooled[pooled.passed]['rank'] == 1).all()
    assert v[(v.test != 'both') & v.passed].shape[0] == 9
    checks = table('scan_copy')
    assert len(checks) == 72 and checks.strongest_abs_corr.max() < .066
    assert len(table('sensitivity')) == 256 and len(table('robustness')) == 192
    print('Verified 48 archive samples, all MLc6 OFF samples and 32 score summaries.')


if __name__ == '__main__':
    run()
