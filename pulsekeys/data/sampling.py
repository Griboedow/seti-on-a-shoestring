"""Derive the frozen stratified sample from the twelve public ZIP directories."""

import csv
import hashlib
import json
import struct
import sys
import time
from pathlib import Path
from urllib.request import Request, urlopen

HERE = Path(__file__).resolve().parent
API = "https://zenodo.org/api/records/18980772"
EXCLUDED = {"J0835-4510", "J0953+0755"}


def _get(url, start, end):
    req = Request(url, headers={"Range": f"bytes={start}-{end - 1}"})
    with urlopen(req, timeout=100) as response:
        if response.status != 206 or not response.getheader(
            "Content-Range", ""
        ).startswith(f"bytes {start}-{end - 1}/"):
            raise ValueError("Unexpected HTTP range")
        body = response.read(end - start)
    if len(body) != end - start:
        raise ValueError("Truncated HTTP range")
    return body


def get(url, start, end):
    """Retry temporary errors without expanding the selected range."""
    for attempt in range(4):
        try:
            return _get(url, start, end)
        except (OSError, ValueError) as exc:
            if attempt == 3:
                raise
            headers = getattr(exc, "headers", {}) or {}
            delay = str(headers.get("Retry-After", "0"))
            time.sleep(max(2 ** (attempt + 1), int(delay) if delay.isdigit() else 0))


def central(row, cache):
    path = cache / (row["key"][:2] + ".cd")
    if not path.exists():
        total = row["size"]
        url = row["links"]["self"]
        buf = get(url, total - 65536, total)
        end = buf.rindex(b"PK\x05\x06")
        *_, size, offset, _ = struct.unpack_from("<4s4H2IH", buf, end)
        path.write_bytes(get(url, offset, offset + size))
    return path.read_bytes()


def entries(blob):
    out = []
    i = 0
    while i < len(blob):
        m = struct.unpack_from("<4s6H3I5H2I", blob, i)
        assert m[0] == b"PK\x01\x02"
        name = blob[i + 46 : i + 46 + m[10]].decode()
        out.append((m[-1], name))
        i += 46 + sum(m[10:13])
    return sorted(out)


def eligible_records(row, cache):
    step = entries(central(row, cache))
    by_source = {}
    for i, (start, name) in enumerate(step):
        if "/1284/single/" not in name:
            continue
        _, psr, utc, _, _, leaf = name.split("/")
        if psr in EXCLUDED:
            continue
        info = by_source.setdefault(
            (psr, utc), {"name": psr, "utc": utc, "archive": row["key"]}
        )
        if leaf.endswith(".spCF"):
            info.setdefault("start", start)
            info["rotations"] = int(leaf[:-5].rsplit("-", 1)[1]) + 1
        if leaf == "pipeline_info.json":
            info["end"] = step[i + 1][0]
    eligible = {}
    for (name, utc), r in sorted(by_source.items()):
        if (
            768 <= r.get("rotations", 0) <= 1536
            and "end" in r
            and 0 < r["end"] - r["start"] <= 14_000_000
        ):
            eligible.setdefault(name, r)
    return list(eligible.values())


def select(records):
    eligible = {r["name"]: r for r in records}
    selected = sorted(
        eligible,
        key=lambda v: hashlib.sha256(("tpa-expansion-v1/" + v).encode()).digest(),
    )[:16]
    return [dict(rank=i + 1, **eligible[s]) for i, s in enumerate(selected)]


def write_verified(path, records, fields):
    """Compare an existing frozen table or create it once."""
    if path.exists():
        with path.open(encoding="utf-8", newline="") as stream:
            old = list(csv.DictReader(stream))
        if old != [{k: str(r[k]) for k in fields} for r in records]:
            raise ValueError(f"{path.name} differs from the archive")
        return
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(records)


def main(cache):
    cache.mkdir(parents=True, exist_ok=True)
    record = cache / "record.json"
    if not record.exists():
        with urlopen(API, timeout=60) as f:
            record.write_bytes(f.read())
    files = sorted(json.loads(record.read_text())["files"], key=lambda r: r["key"])
    frame = []
    rows = []
    directories = []
    for row in files:
        if not row["key"].endswith(".zip"):
            continue
        eligible = eligible_records(row, cache)
        frame.extend(eligible)
        rows.extend(select(eligible))
        directories.append(
            {
                "archive": row["key"],
                "bytes": row["size"],
                "checksum": row["checksum"],
                "url": row["links"]["self"],
                "eligible": len(eligible),
                "directory_sha256": hashlib.sha256(central(row, cache)).hexdigest(),
            }
        )
    rows.sort(key=lambda r: (r["rank"], r["archive"]))
    if len({r["name"] for r in rows}) != len(rows):
        raise ValueError("Duplicate selected source")
    fields = ("name", "utc", "archive", "start", "end", "rotations")
    write_verified(HERE / "sample.csv", rows, (*fields, "rank"))
    write_verified(HERE / "eligible.csv", frame, fields)
    write_verified(HERE / "archives.csv", directories, tuple(directories[0]))
    print(len(directories), "archives,", len(frame), "eligible,", len(rows), "selected")


if __name__ == "__main__":
    main(Path(sys.argv[1]))
