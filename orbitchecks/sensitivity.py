"""Descriptive scales and an exploratory extension after the primary validation."""
import numpy as np
import pandas as pd

from search import ROOT, PROJ, WORDS, LIMIT, kepler_blocks, rank, score, timing
from source import tables


def main():
    meta, df = tables()
    depth = kepler_blocks(df, 'depth', True)
    ids = meta.loc[list(depth)]
    members = ids[ids.duplicated('kepid', keep=False)].index
    oc = kepler_blocks(df, 'oc', True)
    for name, scales in [('depth', [depth[k][0] for k in members]),
                         ('timing', [v[0] for v in oc.values()])]:
        print(name, 'planets, min/median/max early uncertainty:',
              len(scales), np.percentile(scales, [0, 50, 100]))

    frozen = pd.read_csv(ROOT / 'predictions.csv').set_index('test')
    threshold = frozen.at['timing', 'early_min']
    print('Noise gain by shift and harmonic:', np.linalg.norm(PROJ, axis=-1))
    rows = []
    for strength in [1., 2., 4.]:
        hits = np.zeros(8, dtype=int)
        for scale, blocks in oc.values():
            a, b = map(timing, blocks)
            for j, word in enumerate(WORDS):
                delta = strength * scale * (PROJ @ word)[:, :, None]
                training = score(a + delta).min(axis=1)
                if training[j] > threshold and np.argmax(training) == j:
                    hits[j] += max(map(rank, (b + delta)[j])) <= LIMIT
        rows.extend(dict(strength=strength, shift=j, planets=len(oc), hits=n)
                    for j, n in enumerate(hits))
        print('Strength, counts by origin, total:', strength, hits, hits.sum())
    # Shift zero must reproduce the result in the primary report.
    primary = pd.read_csv(ROOT / 'recovery.csv')
    assert rows[0]['hits'] == primary.query("test=='timing' and added==1.0").recovered.iloc[0]
    pd.DataFrame(rows).to_csv(ROOT / 'timing_power.csv', index=False)


if __name__ == '__main__':
    main()
