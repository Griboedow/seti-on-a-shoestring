"""Look up archived S/N on the three pairs which recovered simulated screens."""

import gzip
import re
import tarfile

import numpy as np
import pandas as pd

from reduce import ARCHIVE, BANDS, DIGEST, HERE, source

SENSITIVE = (("B1937+21", "A1500"), ("B1937+21", "G820"), ("J1600-3053", "G820"))


def run():
    archive = source(16051178, ARCHIVE, DIGEST)
    data = pd.read_csv(HERE / "visits.csv.gz", dtype=str)
    archive_snr = {}
    cuts = []
    with tarfile.open(archive, mode="r|gz") as tar:
        for m in tar:
            if "/wideband/config/" in m.name and m.name.endswith(".wb.yaml"):
                text = tar.extractfile(m).read().decode()
                cuts.append(int(re.search(r"snr-cut:\s*([0-9]+)", text)[1]))
            if "/wideband/tim/" not in m.name or not m.name.endswith(".wb.tim"):
                continue
            star = m.name.split("/")[-1].split("_")[0]
            if star not in {a for a, _ in SENSITIVE}:
                continue
            for line in tar.extractfile(m).read().decode().splitlines():
                if line.startswith("C ") or "-f " not in line:
                    continue
                q = line.split()
                band = q[q.index("-f") + 1]
                if not band.endswith(("GUPPI", "PUPPI")):
                    continue
                key = (star, band, float(q[2]), float(q[q.index("-flux") + 1]))
                assert key not in archive_snr
                archive_snr[key] = float(q[q.index("-snr") + 1])
    assert len(cuts) == 76 and set(cuts) == {25}
    rows = []
    for star, pair in SENSITIVE:
        sub = data[(data.star == star) & (data.pair == pair)]
        out = {"star": star, "pair": pair}
        for j, band in enumerate(BANDS[pair]):
            times = sub[f"{j}_mjd"].map(float)
            flux = sub[f"{j}_flux"].map(float)
            out[f"{j}_mjd"] = times
            out[f"{j}_snr"] = [
                archive_snr[(star, band, t, f)]
                for t, f in zip(times, flux, strict=True)
            ]
        rows.append(pd.DataFrame(out))
    df = pd.concat(rows)
    assert np.isfinite(df[["0_snr", "1_snr"]]).all().all()
    raw = df.to_csv(index=False).encode()
    (HERE / "snr.csv.gz").write_bytes(gzip.compress(raw, mtime=0))
    print(
        df.groupby(["star", "pair"])[["0_snr", "1_snr"]].agg(["min", "median", "max"])
    )


if __name__ == "__main__":
    run()
