"""Descriptive phase and epoch checks of the training leader, after validation."""
from pathlib import Path
import hashlib

import numpy as np
import pandas as pd
import requests

from search import ROOT, SCR, EPOCH, load, aggregate

URL = 'https://www.astrouw.edu.pl/ogle/ogle4/OCVS/smc/ecl/remarks.txt'


def run():
    top = pd.read_csv(ROOT / 'predictions.csv').id.iloc[0]
    table = pd.read_csv(ROOT / 'selection.csv')
    epoch = table.set_index('id').at[top, 'epoch']
    parts = []
    for name, split, data in load(True):
        if name == top and split != 'V':
            parts.append(data)
        if name == top and split == 'V':
            break
    x = np.concatenate(parts)
    center = abs(x[:, 1]) <= .02
    quad = (abs(x[:, 1]) >= .18) & (abs(x[:, 1]) <= .32)
    rows = []
    for late in (False, True):
        m = (x[:, 0] >= EPOCH) == late
        c = aggregate(x[m & center])
        q = np.mean([aggregate(x[m & quad & (x[:, 1]*s > 0)])[0] for s in (-1, 1)])
        rows.append((q, c[0], c[1], c[2]))
    early, late = rows
    print(top, epoch, 'quadrature, center, center error, center nights', rows)
    print('center prediction for common grey dimming', early[1]*late[0]/early[0])
    path = SCR / 'remarks.txt'
    if not path.exists():
        r = requests.get(URL, timeout=30)
        r.raise_for_status()
        path.write_bytes(r.content)
    remarks = path.read_bytes()
    print('catalog comments', hashlib.sha256(remarks).hexdigest(),
          [s for s in remarks.splitlines() if top.encode() in s])

    # Nearest disjoint phases across the split. Choose closer matches first.
    a, b = x[x[:, 0] < EPOCH], x[x[:, 0] >= EPOCH]
    delta = abs(((a[:, None, 1]-b[:, 1])+.5) % 1 - .5)
    ii, jj = np.where(delta <= .01)
    pairs, used_a, used_b = [], set(), set()
    for k in np.argsort(delta[ii, jj], kind='stable'):
        i, j = ii[k], jj[k]
        if i in used_a or j in used_b:
            continue
        used_a.add(i)
        used_b.add(j)
        pairs.append((int(np.floor((b[j, 1]+.05) % 1 * 10)), a[i, 2], b[j, 2]))
    d = pd.DataFrame(pairs, columns=['bin', 'a', 'b'])
    d['loss'] = d.a-d.b
    d['fraction'] = 1-d.b/d.a
    result = d.groupby('bin').agg(pairs=('a', 'size'), median_loss=('loss', 'median'),
                                   median_fraction=('fraction', 'median')).reset_index()
    result['phase_center'] = result.bin/10
    print(result.to_string(index=False))
    result.to_csv(ROOT / 'profile.csv', index=False, float_format='%.10g')


if __name__ == '__main__':
    run()
