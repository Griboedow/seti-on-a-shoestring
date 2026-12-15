"""Serial, cached downloads of full Level 1b detectors, masks and official PSFs."""

import gzip
import hashlib
import time

import pandas as pd
import requests

from prepare import ROOT, SCRATCH

IBE = "https://irsa.ipac.caltech.edu/ibe/data/wise"
PSF = "https://irsa.ipac.caltech.edu/data/WISE/docs/release/All-Sky/expsup/data/psf"
LAST = 0.0
SESSION = requests.Session()
SESSION.headers.update(
    {"User-Agent": "WISE-wing-photometry/1.0 (public research, serial)"}
)


def urls():
    for band in [1, 2]:
        yield f"{PSF}/pass2_w{band}_psf.tar.gz"
    for r in pd.read_csv(ROOT / "frames.csv").itertuples():
        prefix = (
            "allsky/4band_p1bm_frm" if r.run == "four" else "cryo_3band/3band_p1bm_frm"
        )
        directory = f"{IBE}/{prefix}/{r.scan_id[-2:]}/{r.scan_id}/{r.frame_num:03d}"
        for band in [1, 2]:
            stem = f"{r.scan_id}{r.frame_num:03d}-w{band}"
            for product in ["int-1b.fits", "msk-1b.fits.gz"]:
                yield f"{directory}/{stem}-{product}"


def get(url):
    global LAST
    name = url.split("/")[-1]
    path = SCRATCH / name
    if not path.exists():
        for attempt in range(5):
            time.sleep(max(0.0, LAST + 6 - time.monotonic()))
            LAST = time.monotonic()
            try:
                r = SESSION.get(url, timeout=(30, 160))
                r.raise_for_status()
                raw = r.content
                if raw.startswith(b"\x1f\x8b"):
                    raw = gzip.decompress(raw)
                if name.endswith(".tar.gz"):
                    assert raw[257:262] in [b"ustar", b"\x00" * 5] and len(raw) > 100000
                else:
                    assert raw.startswith(b"SIMPLE") and len(raw) > 100000
                temp = path.with_suffix(".part")
                temp.write_bytes(r.content)
                temp.replace(path)
                break
            except (
                requests.RequestException,
                AssertionError,
                EOFError,
                gzip.BadGzipFile,
            ) as exc:
                print(name, repr(exc), flush=True)
                if (
                    attempt == 4
                    or getattr(getattr(exc, "response", None), "status_code", 0) == 404
                ):
                    raise
                delay = getattr(getattr(exc, "response", None), "headers", {}).get(
                    "Retry-After", "0"
                )
                time.sleep(max(40 * 2**attempt, int(delay) if delay.isdigit() else 0))
    return {
        "name": name,
        "bytes": path.stat().st_size,
        "sha256": hashlib.sha256(path.read_bytes()).hexdigest(),
        "url": url,
    }


def main():
    SCRATCH.mkdir(exist_ok=True)
    records = []
    for i, url in enumerate(urls(), 1):
        r = get(url)
        records.append(r)
        print(i, time.strftime("%H:%M:%S"), r["name"], r["bytes"], flush=True)
    df = pd.DataFrame(records)
    print("Transfer bytes", df.bytes.sum())
    manifest = ROOT / "downloads.csv"
    if manifest.exists():
        pd.testing.assert_frame_equal(df, pd.read_csv(manifest))
    else:
        df.to_csv(manifest, index=False, lineterminator="\n")


if __name__ == "__main__":
    main()
