"""Extend the file-level audit to every MLc6 comparison-scan sample."""
import hashlib

import numpy as np
import pandas as pd

from archive_index import ROOT, read
from remote_h5 import cutout


def digest(row):
    return hashlib.sha256(row.astype('<f4').tobytes()).hexdigest()


def run():
    frames, meta = read()
    files = pd.read_csv(ROOT / 'archive_index.csv')
    sample = pd.read_csv(ROOT / 'source_check.csv')
    checks = []
    for scan in [1, 3, 5]:
        sel = lambda x: x[(x.candidate == 'mlc6') & (x.scan == scan)].iloc[0]
        rec = sel(files).to_dict()
        m = sel(meta)
        j0 = int(sel(sample).raw_first_index)
        grid = m.fch1 + m.foff * (j0 - np.arange(4096))
        freq, power, header = cutout(rec, grid[2048], 4096,
                                      rows=range(16), limit=62_000_000)
        assert header['source_name'] == rec['source'] == m.source
        assert header['first_native_index'] == j0
        assert header['tstart'] == m.tstart
        assert header['tsamp'] == m.tsamp
        assert header['nt'] == 16
        assert np.max(abs(freq - grid)) < 1e-10
        for i, row in enumerate(power):
            eq = (frames['mlc6'] == row).sum(axis=-1)
            assert eq[scan, i] == 4096 and np.sum(eq == 4096) == 1
            checks.append(dict(scan=scan, source=m.source, time_row=i,
                               identical_bins=int(eq[scan, i]),
                               runner_up_bins=int(np.sort(eq.ravel())[-2]),
                               sha256_raw=digest(row),
                               sha256_cutout=digest(frames['mlc6'][scan, i])))
        print(m.source, 'new bytes', header['downloaded_bytes'], flush=True)
    out = pd.DataFrame(checks)
    assert len(out) == 48 and (out.sha256_raw == out.sha256_cutout).all()
    out.to_csv(ROOT / 'mlc6_off.csv', index=False)
    print('MLc6 OFF samples verified', out.identical_bins.sum())


if __name__ == '__main__':
    run()
