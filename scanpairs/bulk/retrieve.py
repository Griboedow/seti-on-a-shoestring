"""Read selected Gaia DR4 epoch columns for preselected stars by HTTP ranges."""
from pathlib import Path
import argparse
import csv
import hashlib
import io
import re
import time

from astropy.io import fits
from astropy.table import Table
import numpy as np
import pyarrow as pa
import pyarrow.compute as pc
import pyarrow.parquet as pq
import requests

import compact

HERE = Path(__file__).resolve().parent
SCR = HERE / "scratch"
SCR.mkdir(exist_ok=True)
BASE = "https://cdn.gea.esac.esa.int/Gaia/gdr4/"
PRODUCTS = {
    "EPOCH_PHOTOMETRY": ("Photometry/EpochPhotometry/", "EpochPhotometry.txt",
                         ["source_id", "transit_id", "g_obs_time", "g_flux", "g_flux_error", "g_n_obs"]),
    "EPOCH_ASTROMETRY": ("Golden_sample/EpochAstrometryGoldenSample/", "Astro.txt",
                         ["source_id", "transit_id", "scan_pos_angle"]),
}
MAX_RANGE = 8 * 1024**2
TAIL = 65536


class Client:
    def __init__(self):
        self.session = requests.Session()
        self.session.headers.update({"Accept-Encoding": "identity", "User-Agent": "scanpairs-range/1"})
        self.n = self.total = 0

    def request(self, url, pos=None, size=TAIL):
        assert 0 < size <= MAX_RANGE
        assert pos is None or pos >= 0
        request = f"bytes=-{size}" if pos is None else f"bytes={pos}-{pos+size-1}"
        for attempt in range(3):
            time.sleep(.07 if attempt == 0 else attempt * 3)
            try:
                self.n += 1
                with self.session.get(url, headers={"Range": request}, stream=True, timeout=(15, 45)) as response:
                    response.raise_for_status()
                    if response.status_code != 206:
                        raise ValueError(f"Range unavailable, got HTTP {response.status_code}")
                    parts = re.fullmatch(r"bytes (\d+)-(\d+)/(\d+)", response.headers["Content-Range"])
                    start, end, length = map(int, parts.groups())
                    expected = length - size if pos is None else pos
                    if start != expected or end != start + size - 1 or end >= length:
                        raise ValueError(f"Range mismatch {request}, received {start}-{end}/{length}")
                    data = response.raw.read(size)
                    self.total += len(data)
                    if len(data) != size:
                        raise requests.RequestException("Incomplete range")
                    return data, length
            except requests.RequestException:
                if attempt == 2:
                    raise

    def manifest(self, product):
        subdir, local, _ = PRODUCTS[product]
        path = SCR / local
        if not path.exists():
            with self.session.get(BASE + subdir + "_MD5SUM.txt", timeout=(15, 45), stream=True) as resp:
                resp.raise_for_status()
                buf = resp.raw.read(MAX_RANGE)
                if len(buf) == MAX_RANGE or not re.match(rb"[0-9a-f]{32}  \./data/region=", buf):
                    raise ValueError("Unexpected manifest")
                path.write_bytes(buf)
        return path.read_text().splitlines()


def paths(manifest, product, source):
    reg = f"{source >> 59:X}" + "".join(str((source >> (59 - 2*i)) & 3) for i in range(1, 13))
    selection = []
    for line in manifest:
        if not line.endswith(".parquet"):
            continue
        file = line.split()[1].removeprefix("./")
        if reg.startswith(file.split("region=")[1].split("/")[0]):
            selection.append(BASE + PRODUCTS[product][0] + file)
    assert selection
    return sorted(selection)


def unpack_int(data):
    assert len(data) == 8
    return int.from_bytes(data, "little", signed=True)


def column(group, name):
    cols = [c for c in group[1] if c[3][3][0].decode() == name]
    assert len(cols) == 1
    return cols[0]


def bounds(group):
    stats = column(group, "source_id")[3][12]
    return unpack_int(stats[6] if 6 in stats else stats[2]), unpack_int(stats[5] if 5 in stats else stats[1])


class Remote:
    def __init__(self, client, url):
        self.client, self.url = client, url
        self.tail, self.length = client.request(url)
        assert self.tail[-4:] == b"PAR1"
        size = int.from_bytes(self.tail[-8:-4], "little")
        raw = self.get(self.length-size-8, size)
        self.footer = compact.load(raw)
        assert compact.dump(self.footer) == raw
        self.groups = self.footer[4]
        self.lo = min(bounds(g)[0] for g in self.groups)
        self.hi = max(bounds(g)[1] for g in self.groups)

    def get(self, pos, size):
        assert pos >= 4 and pos + size <= self.length
        if pos >= self.length - len(self.tail):
            j = pos - (self.length - len(self.tail))
            return self.tail[j:j+size]
        data, length = self.client.request(self.url, pos, size)
        assert length == self.length
        return data

    def locations(self, col):
        return compact.load(self.get(col[4], col[5]))[1]

    def page(self, group, col, loc, nrows):
        # Build a transient one-page Parquet file, preserving physical and logical types.
        cm = col[3]
        page = self.get(loc[1], loc[2])
        f = io.BytesIO(page)
        h = compact.read(f, 12)
        assert h[1] in (0, 3) and f.tell() + h[3] == len(page)
        nvalues = h[5 if h[1] == 0 else 8][1]
        usize = f.tell() + h[2]
        dictionary = b""
        if 11 in cm:
            dictionary = self.get(cm[11], cm[9] - cm[11])
            d = io.BytesIO(dictionary)
            di = compact.read(d, 12)
            assert di[1] == 2 and d.tell() + di[3] == len(dictionary)
            usize += d.tell() + di[2]
        meta = cm.subset([1, 2, 3, 4, 5, 6, 7, 9, 11])
        meta[5], meta[6], meta[7], meta[9] = nvalues, usize, len(dictionary)+len(page), 4+len(dictionary)
        if dictionary:
            meta[11] = 4
        chunk = col.subset([2, 3])
        chunk[2], chunk[3] = 0, meta
        rg = group.subset([1, 2, 3])
        rg[1], rg[2], rg[3] = compact.Vector(12, [chunk]), usize, nrows
        footer = self.footer.subset([1, 2, 3, 4])
        footer[3], footer[4] = nrows, compact.Vector(12, [rg])
        root = footer[2][0].subset(footer[2][0])
        root[5] = 1
        start = next(j for j, elem in enumerate(footer[2]) if elem[4] == cm[3][0])
        branch = footer[2][start:start+len(cm[3])]
        assert [x[4] for x in branch] == cm[3]
        footer[2] = compact.Vector(12, [root, *branch])
        md = compact.dump(footer)
        buf = b"PAR1" + dictionary + page + md + len(md).to_bytes(4, "little") + b"PAR1"
        arr = pq.ParquetFile(pa.BufferReader(buf)).read(use_threads=False).column(0)
        assert len(arr) == nrows
        return arr

    def target(self, group, source, fields):
        sid = column(group, "source_id")
        locs = self.locations(sid)
        idx = compact.load(self.get(sid[6], sid[7]))
        assert len(locs) == len(idx[1])
        offsets = [l[3] for l in locs] + [group[3]]
        rows = []
        for j, loc in enumerate(locs):
            if not idx[1][j] and unpack_int(idx[2][j]) <= source <= unpack_int(idx[3][j]):
                arr = self.page(group, sid, loc, offsets[j+1]-offsets[j])
                hit = pc.indices_nonzero(pc.equal(arr, source)).to_numpy().astype(np.int64)
                rows.extend(hit + offsets[j])
        if not rows:
            return
        rows = np.array(rows)
        data = {"source_id": [source] * len(rows)}
        for name in fields[1:]:
            col = column(group, name)
            locs = self.locations(col)
            offsets = [l[3] for l in locs] + [group[3]]
            selected = []
            for j, loc in enumerate(locs):
                i, k = np.searchsorted(rows, offsets[j:j+2])
                if i < k:
                    arr = self.page(group, col, loc, offsets[j+1]-offsets[j])
                    selected.extend(pc.take(arr, rows[i:k]-offsets[j]).to_pylist())
            assert len(selected) == len(rows)
            data[name] = selected
        return data


def targets(client, urls, source, fields):
    # Test every possible file's source ID bounds, independent of file order.
    for url in urls:
        file = Remote(client, url)
        if file.lo <= source <= file.hi:
            for j, group in enumerate(file.groups):
                low, high = bounds(group)
                if low <= source <= high:
                    result = file.target(group, source, fields)
                    if result:
                        yield url, j, result


def write_fits(out, data):
    table = Table()
    for name, values in data.items():
        if name in ("source_id", "transit_id"):
            assert None not in values
            table[name] = np.asarray(values, dtype=np.int64)
        elif name == "scan_pos_angle":
            width = max(len(x) if x is not None else 0 for x in values)
            assert width > 0
            matrix = np.full((len(values), width), np.nan)
            for i, x in enumerate(values):
                if x is not None:
                    matrix[i, :len(x)] = x
            table[name] = matrix
        else:
            table[name] = np.asarray(values, dtype=np.float64)
    tmp = out.with_suffix(".tmp")
    table.write(tmp, format="fits", overwrite=True)
    check = fits.getdata(tmp, 1, memmap=False)
    for name in data:
        assert np.array_equal(check[name], table[name], equal_nan=True)
    tmp.replace(out)


def retrieve(client, pair, source, product):
    t = time.perf_counter()
    before = client.total
    n = client.n
    urls = paths(client.manifest(product), product, source)
    fields = PRODUCTS[product][2]
    data = {field: [] for field in fields}
    parts = []
    for url, group, result in targets(client, urls, source, fields):
        parts.append(url.split("/")[-1] + f"#{group}")
        for field in fields:
            data[field].extend(result[field])
    assert data["source_id"] and set(data["source_id"]) == {source}
    out = SCR / f"{source}_{product}.fits"
    write_fits(out, data)
    stats = dict(pair=pair, source_id=source, product=product, files_tested=len(urls), requests=client.n-n,
                 bytes=client.total-before, seconds=round(time.perf_counter()-t, 2), rows=len(data["source_id"]),
                 parts=" ".join(parts), sha256=hashlib.sha256(out.read_bytes()).hexdigest())
    print(stats, flush=True)
    return stats


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sel = parser.add_mutually_exclusive_group()
    sel.add_argument("--pairs", type=int, nargs="+", default=[1])
    sel.add_argument("--all", action="store_true", help="Run all 40 preselected fainter components")
    parser.add_argument("--resume", action="store_true", help="Reuse previous FITS if their recorded SHA-256 agrees")
    parser.add_argument("--product", choices=list(PRODUCTS))
    args = parser.parse_args()
    with (HERE.parent / "systems.csv").open(encoding="utf-8-sig") as f:
        ids = {int(r["pair"]): int(r["dr42"]) for r in csv.DictReader(f)}
    assert len(ids) == len(set(ids.values())) == 40
    client = Client()
    log = SCR / "retrieval.csv"
    previous = {}
    if args.resume and log.exists():
        with log.open(encoding="utf-8") as f:
            previous = {(int(r["source_id"]), r["product"]): r["sha256"] for r in csv.DictReader(f)}
    failed = []
    for pair in (ids if args.all else args.pairs):
        for product in ([args.product] if args.product else PRODUCTS):
            outpath = SCR / f"{ids[pair]}_{product}.fits"
            if outpath.exists() and previous.get((ids[pair], product)) == hashlib.sha256(outpath.read_bytes()).hexdigest():
                continue
            try:
                result = retrieve(client, pair, ids[pair], product)
            except Exception as exc:
                print("Failed", pair, product, type(exc).__name__, str(exc), flush=True)
                failed.append((pair, product))
                continue
            with log.open("a", encoding="utf-8", newline="") as f:
                out = csv.DictWriter(f, fieldnames=result)
                if f.tell() == 0:
                    out.writeheader()
                out.writerow(result)
    if failed:
        raise RuntimeError(f"Unfinished products {failed}")


if __name__ == "__main__":
    main()
