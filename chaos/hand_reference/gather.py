"""Extract time-aligned prompt, near and earlier windows, preserving each circular hand."""
import argparse
from concurrent.futures import ThreadPoolExecutor
from hashlib import md5, sha256
import json
import pickletools
import struct
import zlib

import numpy as np

if __package__:
    from . import hand_ranges as hr
else:
    import hand_ranges as hr


ROOT, SCR, DATES, BANDS = hr.ROOT, hr.SCR, hr.DATES, hr.BANDS
CHECKS = ROOT / "acquire_lock.json"
SECTIONS = {"development": (640, 2560), "confirmation": (3201, 3393)}
STOP = 3394  # Includes the right-hand confirmation neighbor.
NSAMP = 12500
WINDOWS = (slice(1250, 1750), slice(2650, 3150), slice(150, 650))
# From Zenodo's md5_checksums.txt, itself MD5 cba0e31a7fe06375ece82be439a5811d.
COMPLETE_MD5 = dict(zip(BANDS, (
    "20c26b63302ff6e8575790444d27439d", "d5ab91df2c60f0e9949783299b525b12",
    "a4c69c886f18f1982138185743931f56", "5355261b9f2b362a87c467ea060a5319",
    "92fc46104961553e0aa93aa61301d472", "2a791b8927e76559837c0bd98070bf43",
    "572ea869dd9d8b48def3ac18b8146a65", "d0b94727be4ba1961be17c90bfe48a9d")))
check = hr.check


def receipt(paths):
    return {f.name: sha256(f.read_bytes().replace(b"\r\n", b"\n")).hexdigest()
            for f in paths}


def manifests():
    """Check all range boundaries and hashes carried forward from earlier work."""
    hr.lock_protocol()
    _, members = hr.archive()
    planned, recorded = hr.layout(), hr.records(hr.MANIFEST)
    check(len(planned) == len(recorded), "Wrong manifest length")
    groups = {}
    for p, r in zip(planned, recorded):
        check(all(str(v) == r[k] for k, v in p.items() if k != "sha256" or v),
              "Incorrect byte range or old hash")
        check(len(r["sha256"]) == 64, "Missing digest")
        groups.setdefault(r["member"], []).append({**p, "sha256": r["sha256"]})
    return members, groups


def inflate(member, ranges, expected_md5):
    """Check the compressed spans during a single pass through this ZIP member."""
    engine = zlib.decompressobj(-15)
    crc = total = 0
    digest = md5(usedforsecurity=False)
    for j, r in enumerate(ranges):
        path = hr.cached(r["prior"], r["start"], r["bytes"])
        check(path.stat().st_size == r["bytes"], f"Wrong length for {path.name}")
        raw_hash = sha256()
        with path.open("rb") as stream:
            if j == 0:
                header = stream.read(65)
                raw_hash.update(header)
                check(header[:4] == b"PK\x03\x04" and
                      struct.unpack_from("<HH", header, 26) == (35, 0) and
                      header[30:].decode("ascii") == member.filename, "ZIP member header")
                check(struct.unpack_from("<III", header, 14) ==
                      (member.CRC, member.compress_size, member.file_size), "ZIP central metadata")
            for raw in iter(lambda: stream.read(1024**2), b""):
                raw_hash.update(raw)
                part = engine.decompress(raw)
                total += len(part)
                if expected_md5:
                    crc = zlib.crc32(part, crc)
                    digest.update(part)
                yield part
        check(raw_hash.hexdigest() == r["sha256"], f"Range mismatch in {path.name}")
    check(not engine.unused_data and not engine.unconsumed_tail, "ZIP stream overrun")
    if expected_md5:
        check(engine.eof and total == member.file_size and crc == member.CRC,
              "Incomplete member or incorrect CRC")
        check(digest.hexdigest() == expected_md5, "Release MD5 mismatch")
    else:
        check(not engine.eof and total < member.file_size, "Expected a member prefix")


class Cursor:
    """Supply binary pickle opcodes to pickletools without unpickling objects."""
    def __init__(self, blocks):
        self.blocks = blocks
        self.buf = bytearray()
        self.pos = 0

    def tell(self):
        return self.pos

    def read(self, n):
        check(0 <= n <= NSAMP * 16, "Unexpected serialized field length")
        while len(self.buf) < n:
            more = next(self.blocks, None)
            check(more is not None, "Insufficient ZIP prefix")
            self.buf.extend(more)
        b = bytes(self.buf[:n])
        del self.buf[:n]
        self.pos += n
        return b


def parse(day, freq, chunks):
    # Decode only the three requested windows. Discard unused records after old-cache checks.
    windows = np.empty((STOP, 3, 2, 500), dtype="<c8")
    fields, times, metadata = set(), [], []
    k = 0
    for op, value, _ in pickletools.genops(Cursor(chunks)):
        if op.name == "BINBYTES" and len(value) == NSAMP * 16:
            check(k < STOP and len(times) == 2*k, "Record ordering")
            y = np.frombuffer(value, "<c8").reshape(NSAMP, 2).T
            for j, cut in enumerate(WINDOWS):
                windows[k, j] = y[:, cut]
            k += 1
        elif op.name == "BYTEARRAY8" and len(value) == 8:
            times.append(struct.unpack("<d", value)[0])
        elif op.name == "SHORT_BINBYTES" and len(value) == 8:
            metadata.append(struct.unpack("<d", value)[0])
            if k == STOP and metadata[-1] == freq and len(times) == 2*k:
                break
        elif op.name == "SHORT_BINUNICODE":
            fields.add(value)
    check({"DualPolarizationSignal", "c8", "<", "circular", "utc", "MHz", "_jd1", "_jd2"}
          <= fields, "Signal descriptor mismatch")
    check(k == STOP and len(times) == 2*k and set(metadata) == {3.125, freq}
          and metadata.count(freq) == k, "Invalid sampling metadata")
    # Exhaust even the unused suffix to verify the range hashes and complete-member checksums.
    for _ in chunks:
        pass
    jd1, jd2 = np.array(times).reshape(-1, 2).T
    t = ((jd1 - 2400000.5 - day) + jd2) * 86400
    check((np.diff(t) > 0).all() and t[0] >= 0 and t[-1] < 86400, "Invalid times")
    check(np.isfinite(windows).all(), "Nonfinite input")
    return t, windows


def earlier(day, freq, t, x):
    """Cross-check overlap with earlier reductions when those optional caches are present."""
    checks = [("band_diversity", freq, slice(0, 641), slice(0, 640))]
    if freq in (327., 352.):
        checks += [("reference_age", int(freq), slice(0, 2561), slice(0, 2561)),
                   ("differential_tail", int(freq), slice(2559, 3201), slice(2560, 3200))]
    for folder, band, tcut, xcut in checks:
        p = hr.OLD / folder / "scratch" / f"{day}_{band}.npz"
        if p.exists():
            with np.load(p, allow_pickle=False) as old:
                np.testing.assert_array_equal(old["t"], t[tcut])
                np.testing.assert_array_equal(old["x"], x[xcut])


def cache_path(day, freq):
    return SCR / f"hand_{day}_{freq:.4f}.npz"


def parts(t, x):
    # Neighbors contribute timestamps only. Leave the exclusion rule to the receiver.
    out = {}
    for label, (a, b) in SECTIONS.items():
        out[label + "_t"] = t[a-1:b+1]
        out[label + "_x"] = x[a:b]
    return out


def fingerprint(rows):
    return {name: sha256(value.tobytes(order="C")).hexdigest() for name, value in rows.items()}


def build_day(day, manifest, save=False, section=None):
    entries, groups = manifest
    hashes, result = {}, []
    ref = None
    for freq in BANDS:
        name = hr.member(day, freq)
        complete = COMPLETE_MD5[freq] if day == 58298 else None
        t, x = parse(day, freq, inflate(entries[name], groups[name], complete))
        if ref is None:
            ref = t
        np.testing.assert_array_equal(t, ref)
        earlier(day, freq, t, x)
        info = parts(t, x)
        path = cache_path(day, freq)
        hashes[name] = fingerprint(info)
        if save and not path.exists():
            np.savez(path, **info)
        if path.exists():
            with np.load(path, allow_pickle=False) as old:
                for key in info:
                    np.testing.assert_array_equal(info[key], old[key])
        if section:
            result.append(info[section + "_x"].copy())
        print(f"Checked {day} {freq:.4f} MHz", flush=True)
        del x, info
    if section:
        a, b = SECTIONS[section]
        return hashes, (ref[a-1:b+1], np.stack(result, axis=2))
    return hashes, None


def source_lock():
    return receipt([ROOT / n for n in ("gather.py", "hand_ranges.py", "ranges.csv", "plan.json")])


def build():
    m = manifests()
    hashes = {}
    with ThreadPoolExecutor(max_workers=2) as pool:
        runs = [pool.submit(build_day, day, m, save=True) for day in DATES]
        for task in runs:
            h, _ = task.result()
            hashes.update(h)
    lock = dict(files=source_lock(), data=hashes)
    if not CHECKS.exists():
        CHECKS.write_bytes((json.dumps(lock, indent=2, sort_keys=True) + "\n").encode())
    check(json.loads(CHECKS.read_text()) == lock, "Window receipts differ")


def audit():
    """Verify the published byte accounting without requiring any cached voltage files."""
    hr.lock_protocol()
    lock = json.loads(CHECKS.read_text())
    check(lock["files"] == source_lock(), "Acquisition files changed")
    old = hr.old_ranges()
    rows = hr.records(hr.MANIFEST)
    grouped = {hr.member(day, freq): [] for day in DATES for freq in BANDS}
    extra = 0
    for r in rows:
        if r["prior"]:
            check({k: str(v) for k, v in old.pop(int(r["start"])).items()} == r,
                  "Earlier range changed")
        else:
            extra += int(r["bytes"])
        if r["member"] != "central directory":
            grouped[r["member"]].append((int(r["start"]), int(r["bytes"])))
        check(len(bytes.fromhex(r["sha256"])) == 32, "Invalid range digest")
    check(not old and extra == 6190452264 and len(rows) == 453, "Byte accounting changed")
    check(set(lock["data"]) == set(grouped), "Missing band")
    expected = {section + suffix for section in SECTIONS for suffix in ("_t", "_x")}
    for name, spans in grouped.items():
        check(all(a+n == b for (a, n), (b, _) in zip(spans, spans[1:])), "Noncontiguous spans")
        check(set(lock["data"][name]) == expected, "Missing section or field")
        if "58245_" in name:
            check(sum(n for a, n in spans) == 51*hr.CHUNK, "Short prefix")
    for day in DATES:
        for section in SECTIONS:
            check(len({lock["data"][hr.member(day, f)][section + "_t"] for f in BANDS}) == 1,
                  "Timestamp fingerprints disagree")
    return lock


def inputs(day, section, raw=False):
    """Return one neighbor timestamp on both sides and no neighbor waveforms."""
    check(day in DATES and section in SECTIONS, "Unknown date or section")
    lock = audit()
    if raw:
        hashes, (t, x) = build_day(day, manifests(), section=section)
        check(all(lock["data"][k] == v for k, v in hashes.items()), "Regenerated arrays changed")
    else:
        t, arrays = None, []
        for freq in BANDS:
            with np.load(cache_path(day, freq), allow_pickle=False) as f:
                rows = {k: f[k] for k in (section + "_t", section + "_x")}
            h = lock["data"][hr.member(day, freq)]
            check(all(h[k] == v for k, v in fingerprint(rows).items()), "Window digest mismatch")
            if t is None:
                t = rows[section + "_t"]
            np.testing.assert_array_equal(t, rows[section + "_t"])
            arrays.append(rows[section + "_x"])
        x = np.stack(arrays, axis=2)
    a, b = SECTIONS[section]
    check(t.shape == (b-a+2,) and x.shape == (b-a, 3, 8, 2, 500) and x.dtype == np.complex64,
          "Window layout mismatch")
    return t, x


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch", action="store_true", help="Download missing compressed ranges")
    parser.add_argument("--audit", action="store_true", help="Check receipts without recordings")
    opts = parser.parse_args()
    if opts.audit:
        audit()
        print("Verified earlier hashes, byte coverage and timestamp fingerprints.")
        raise SystemExit
    if opts.fetch:
        hr.acquire()
    build()
    for d in DATES:
        for label in SECTIONS:
            times, data = inputs(d, label)
            print(d, label, times.shape, data.shape, data.dtype)
            del data
