"""Save the excluded targets for a separate, disjoint analysis and cross-format tests."""

import numpy as np
import pandas as pd
import pyarrow.parquet as pq
from bulk import FIELDS
from scan import COLS, ID, SEARCH, flags, write


def extract(path, dest, groups=None):
    pf = pq.ParquetFile(path)
    tab = pf.read_row_groups(
        list(range(pf.num_row_groups)) if groups is None else groups,
        columns=list(FIELDS),
        use_threads=False,
    )
    ids = pd.read_csv(SEARCH, usecols=[ID])[ID]
    i = np.flatnonzero(np.isin(tab[ID].to_numpy(), ids))
    s = pd.DataFrame({name: tab[name].to_numpy()[i] for name in FIELDS[:-1]})
    extra = flags(tab, i, s.transit_id.to_numpy())
    write(pd.concat([s, extra], axis=1)[COLS], dest)
