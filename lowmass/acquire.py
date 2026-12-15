"""Read only the small spatial cutouts listed in selection.csv via IRSA."""

import hashlib
import io
import json
import sys
import time
from datetime import UTC, datetime

import pandas as pd
import requests
from astropy.io import fits

from forecast import POS, ROOT, SCR

FOLDER = SCR / "spectra"
FOLDER.mkdir(exist_ok=True)
LIMIT = 850_000_000


def file_for(key):
    return FOLDER / (key + ".fits")


def fetch(session, r):
    assert r.url.startswith(
        "https://irsa.ipac.caltech.edu/ibe/data/spherex/" + r.release + "/level2/"
    )
    p = file_for(r.key)
    if p.exists():
        return
    with session.get(
        r.url, params={"center": POS, "size": ".225"}, timeout=(15, 135), stream=True
    ) as resp:
        resp.raise_for_status()
        raw = resp.raw.read(6_000_000, decode_content=True)
        assert len(raw) < 6_000_000 and raw.startswith(b"SIMPLE")
        link = resp.url
    with fits.open(io.BytesIO(raw)) as h:
        assert abs(h["IMAGE"].header["MJD-BEG"] - r.mjd) < 1.0e-4
        assert h["EPSF"].data["EPSF"].shape[1:] == (33, 33)
        assert h["IMAGE"].data.shape == h["FLAGS"].data.shape
        assert h["EPSF"].header["OVSMPX"] == 5
    meta = {
        "key": r.key,
        "url": link,
        "sha256": hashlib.sha256(raw).hexdigest(),
        "size": len(raw),
    }
    p.with_suffix(".json").write_text(json.dumps(meta))
    p.with_suffix(".tmp").write_bytes(raw)
    p.with_suffix(".tmp").replace(p)
    print(
        datetime.now(UTC).isoformat(timespec="seconds"),
        r.key,
        len(raw),
        flush=True,
    )


def main():
    rows = pd.read_csv(ROOT / "selection.csv")
    if "--first" in sys.argv:
        rows = rows.head(1)
    if "--dr1" in sys.argv:
        rows = rows[rows.release == "dr1"]
    session = requests.Session()
    session.headers.update(
        {
            "User-Agent": "SETI-on-a-Shoestring/1.0 (IRSA differential stellar photometry)"
        }
    )
    for trial in range(3):
        for r in rows.itertuples():
            if file_for(r.key).exists():
                continue
            if sum(p.stat().st_size for p in FOLDER.glob("*.fits")) + 6_000_000 > LIMIT:
                raise RuntimeError("Cutout budget reached")
            started = time.monotonic()
            try:
                fetch(session, r)
            except requests.RequestException as exc:
                print(r.key, type(exc).__name__, str(exc)[:155], flush=True)
                if "--first" in sys.argv:
                    raise
                time.sleep(
                    120
                    if getattr(exc.response, "status_code", 0) in (403, 429, 503)
                    else 30
                )
            time.sleep(max(4.0, 25.5 - (time.monotonic() - started)))
    logs = [
        json.loads(file_for(row.key).with_suffix(".json").read_text())
        for row in rows.itertuples()
        if file_for(row.key).exists()
    ]
    print("Retrieved", len(logs), "of", len(rows), "expected images.")
    if len(logs) == len(rows) and not ("--first" in sys.argv or "--dr1" in sys.argv):
        pd.DataFrame(logs).to_csv(ROOT / "manifest.csv", index=False)


if __name__ == "__main__":
    main()
