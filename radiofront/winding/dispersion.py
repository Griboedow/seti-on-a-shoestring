"""Apply header-only dispersion corrections before comparing pulse longitudes."""

from io import BytesIO
from zipfile import ZipFile

import numpy as np
import pandas as pd
from astropy.io import fits

from inputs import ARCHIVES, HERE, load, source
from search import observations


def align(raw, bins):
    return np.array(
        [
            np.roll(channel, -int(k), axis=0)
            for channel, k in zip(raw, bins, strict=True)
        ]
    )


def coherence(raw):
    corr = np.corrcoef(raw[:, :, 0])
    return np.nanmedian(corr[np.triu_indices(len(corr), 1)])


def correct(archive):
    table = []
    with ZipFile(source(*ARCHIVES["TPA"])) as z:
        for i, name in enumerate(archive["name"]):
            with fits.open(BytesIO(z.read("ar_files/" + name)), memmap=False) as x:
                freq = archive["freq"][i]
                reference = x[0].header["OBSFREQ"]
                dm = x["SUBINT"].header["DM"]
                history = x["HISTORY"].data
                dt = history["TBIN"][-1]
                dedispersed = history["DEDISP"][-1]
                assert np.isfinite(dm) and dt > 0 and reference > 0
                dt_bins = 4148.808 * dm * (1 / freq**2 - 1 / reference**2) / dt
                shifts = (
                    np.zeros(len(freq), dtype=int)
                    if dedispersed
                    else np.rint(dt_bins).astype(int)
                )
                before = coherence(archive["raw"][i])
                archive["raw"][i] = align(archive["raw"][i], shifts)
                after = coherence(archive["raw"][i])
                table.append(
                    [
                        archive["star"][i],
                        dm,
                        reference,
                        dt,
                        dedispersed,
                        before,
                        after,
                        *shifts,
                    ]
                )
            if i % 250 == 0:
                print("shifts", i, flush=True)
    table = pd.DataFrame(
        table,
        columns=[
            "star",
            "dm",
            "reference",
            "tbin",
            "dedispersed",
            "before",
            "after",
            *[f"shift_{j}" for j in range(8)],
        ],
    )
    print(table[["dedispersed", "before", "after"]].describe())
    print("improved", np.sum(table.after > table.before))
    table.to_csv(HERE / "shifts.csv", index=False, float_format="%.12g")


if __name__ == "__main__":
    data = load("TPA")
    correct(data)
    updated = observations("aligned", data)
    original = pd.read_csv(HERE / "TPA.csv")
    keys = ["star", "bins", "searches", "closed", "spread", "tilted", "anchors"]
    pd.testing.assert_frame_equal(original[keys], updated[keys])
