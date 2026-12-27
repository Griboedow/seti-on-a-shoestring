"""Read selected columns of the original ESA files. Cache at most a few files per run."""

import io
import time
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path

import pyarrow.parquet as pq
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
CDN = "https://cdn.gea.esac.esa.int/Gaia/gdr4/Photometry/EpochPhotometry/"
REGIONS = ("9200", "8100", "3322", "231")
FIELDS = (
    "source_id",
    "transit_id",
    "g_n_obs",
    "g_obs_time",
    "g_flux",
    "bp_flux",
    "rp_flux",
    "transit_acq_flags",
    "transit_proc_flags",
    "phot_ccd_proc_flags",
)


def files():
    p = SCR / "sizes"
    if not p.exists():
        r = requests.get(CDN + "_data_file_sizes.txt", timeout=90)
        r.raise_for_status()
        p.write_bytes(r.content)
    for region in REGIONS:
        for line in p.read_text().splitlines():
            if "region=" + region + "/" in line:
                url, n = line.split()
                yield region, CDN + url[2:], int(n)


def block(url, n, start, end):
    for attempt in range(5):
        try:
            headers = {"Range": f"bytes={start}-{end - 1}", "Accept-Encoding": "identity"}
            with requests.get(url, headers=headers, stream=True, timeout=(25, 120)) as r:
                r.raise_for_status()
                if (
                    r.status_code != 206
                    or r.headers.get("Content-Range") != f"bytes {start}-{end - 1}/{n}"
                ):
                    raise OSError(
                        f"Unexpected range {r.status_code} {r.headers.get('Content-Range')}"
                    )
                buf = r.content
                if len(buf) != end - start:
                    raise OSError("Incomplete range")
                return buf
        except (OSError, requests.RequestException):
            if attempt == 4:
                raise
            time.sleep(8 * (attempt + 1))


def get(url, n, columns=FIELDS, footer=65536, workers=2, groups=None, prefix=""):
    """Use a sparse local file. Hash the exact bytes for each requested segment."""
    file = SCR / (prefix + Path(url).name)
    manifest = file.with_suffix(".log")
    if file.exists() and manifest.exists():
        return file, manifest.read_text()
    tail = block(url, n, max(0, n - footer), n)
    meta = pq.read_metadata(io.BytesIO(tail))
    ranges = []
    for j in range(meta.num_row_groups):
        if groups is not None and j not in groups:
            continue
        g = meta.row_group(j)
        for k in range(meta.num_columns):
            c = g.column(k)
            if c.path_in_schema.partition(".")[0] not in columns:
                continue
            start = c.dictionary_page_offset or c.data_page_offset
            end = start + c.total_compressed_size
            if ranges and start - ranges[-1][1] < 50000:
                ranges[-1] = (ranges[-1][0], end)
            else:
                ranges.append((start, end))
    ranges = [(i, min(i + 12_000_000, e)) for s, e in ranges for i in range(s, e, 12_000_000)]
    lines = []
    with file.with_suffix(".part").open("wb") as f:

        def put(pos, buf):
            f.seek(pos)
            f.write(buf)
            lines.append(f"{pos} {len(buf)} {sha256(buf).hexdigest()}")

        f.write(b"PAR1")
        put(n - len(tail), tail)
        with ThreadPoolExecutor(workers) as pool:
            for (s, _), data in zip(ranges, pool.map(lambda x: block(url, n, *x), ranges)):
                put(s, data)
    file.with_suffix(".part").replace(file)
    text = "\n".join(lines) + "\n"
    manifest.write_text(text)
    return file, text


if __name__ == "__main__":
    region, url, n = next(files())
    t = time.monotonic()
    p, log = get(url, n)
    print(p.name, len(log.splitlines()), round(time.monotonic() - t, 1), flush=True)
    a = pq.read_table(p, columns=list(FIELDS), use_threads=False)
    print(a.num_rows, a.nbytes, flush=True)
    for c in FIELDS:
        print(c, a[c].type, a[c].null_count)
