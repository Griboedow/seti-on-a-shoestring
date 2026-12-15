"""Descriptive follow-up after inspecting validation frequencies, outside the protocol."""
from measure import read, ticks, write_csv
import numpy as np


def revisit(key, t, y):
    high, _, f, z = ticks(t, y)
    sec = np.arange(len(f))*.1+.05
    valid = high & (abs(z[:, 1, 2]) >= .04)
    rows = []
    for name, mask in [
            ("hold", (sec >= 105) & (sec < 110)),
            ("outward", (sec >= 115) & (sec < 120)),
            ("return", (sec >= 140) & (abs(3*f-67.32) <= .50))]:
        mask = mask & valid
        idx = np.flatnonzero(mask)
        assert len(idx) and np.all(np.diff(idx) == 1)
        rows.append(dict(record=key, segment=name, ticks=len(idx),
                         start_s=idx[0]*.1, end_s=(idx[-1]+1)*.1,
                         first_Hz=3*f[idx[0]], last_Hz=3*f[idx[-1]],
                         median_Hz=np.median(3*f[mask]),
                         input_V3=np.median(abs(z[mask, 1, 2])),
                         force_N3=np.median(abs(z[mask, 1, 1])),
                         laser_m_s=np.median(abs(z[mask, 0, 0]))))
    return rows


if __name__ == "__main__":
    write_csv("revisit.csv", [row for key in [6, 7] for row in revisit(key, *read(key))])
