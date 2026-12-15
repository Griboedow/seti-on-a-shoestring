"""Offline regression for cross-page and cross-group extraction, including nulls."""
import io

import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq

from retrieve import TAIL, targets


class Memory:
    def __init__(self, dataset, page_version):
        out = io.BytesIO()
        pq.write_table(dataset, out, data_page_version=page_version, data_page_size=4096,
                       row_group_size=6000, write_batch_size=64, write_page_index=True,
                       use_dictionary=["source_id", "g_n_obs"], compression="zstd")
        self.raw = out.getvalue()
        self.bytes = 0

    def request(self, url, pos=None, size=TAIL):
        self.bytes += size
        i = len(self.raw) - size if pos is None else pos
        assert i >= 0 and i + size <= len(self.raw)
        return self.raw[i:i+size], len(self.raw)


def main():
    rng = np.random.default_rng(20261215)
    n = 18000
    source = 2**59 + 50
    ids = 2**59 + np.arange(n) // 117
    sample = pa.table(dict(
        source_id=ids, transit_id=2**58 + np.arange(n, dtype=np.int64),
        g_flux=pa.array(rng.standard_normal(n), mask=rng.random(n) < .02),
        g_n_obs=rng.integers(1, 11, n, dtype=np.int16),
        scan_pos_angle=pa.array([[None if i % 4 == 0 else float(i), *row] for i, row in
                                 enumerate(rng.normal(size=(n, 9)))])))
    # Place the target across a row group boundary, crossing several angle pages.
    for version in ("1.0", "2.0"):
        client = Memory(sample, version)
        result = {name: [] for name in sample.column_names}
        groups = []
        for _, group, values in targets(client, ["in_memory"], source + 1, sample.column_names):
            groups.append(group)
            for name in sample.column_names:
                result[name].extend(values[name])
        assert groups == [0, 1]
        assert result == sample.filter(pc.equal(sample["source_id"], source + 1)).to_pydict()
        assert client.bytes < len(client.raw) / 4
        print("PASS", version, len(result["source_id"]), "rows across", len(groups), "groups")


if __name__ == "__main__":
    main()
