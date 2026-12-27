"""DR24 red-band matches to the frozen field queue."""

import hashlib
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT / "scratch"
SCR.mkdir(exist_ok=True)
PRIOR = ROOT.parents[1] / "isolated" / "palomar"
BASE = "https://irsa.ipac.caltech.edu/data/ZTF/lc/lc_dr24/"


def queue():
    if (ROOT / "queue.csv").exists():
        return pd.read_csv(ROOT / "queue.csv")
    checksum = PRIOR / "scratch" / "csum"
    if not checksum.exists():
        checksum = SCR / "checksums"
        r = requests.get(BASE + "checksum.md5", timeout=120)
        r.raise_for_status()
        checksum.write_bytes(r.content)
    md = {
        name.lstrip("./"): digest
        for digest, name in [line.split() for line in checksum.read_text().splitlines()]
    }
    d = (
        pd.read_csv(PRIOR / "queue.csv")
        .head(21)[["field", "rcid", "ra", "dec", "file"]]
        .copy()
    )
    d["file"] = d.file.str.replace("_zg_", "_zr_")
    d["md5"] = [md[x] for x in d.file]
    d.to_csv(ROOT / "queue.csv", index=False, float_format="%.14g")
    return d


def download(r):
    path = SCR / Path(r.file).name
    if (SCR / f"p{r.Index}.npz").exists() or path.exists():
        return
    while len(list(SCR.glob("*.parquet"))) >= 4:
        time.sleep(2.0)
    for delay in (1, 20, 60):
        try:
            time.sleep(delay)
            temp = path.with_suffix(".tmp")
            start = time.monotonic()
            with requests.get(BASE + r.file, stream=True, timeout=(20, 125)) as reply:
                reply.raise_for_status()
                with temp.open("wb") as f:
                    for part in reply.iter_content(512 * 1024):
                        f.write(part)
            with temp.open("rb") as f:
                assert hashlib.file_digest(f, "md5").hexdigest() == r.md5
            temp.replace(path)
            print(
                "ok",
                r.Index,
                path.stat().st_size,
                round(time.monotonic() - start, 1),
                flush=True,
            )
            return
        except requests.RequestException as e:
            print("failed", r.Index, type(e).__name__, str(e)[:55], flush=True)
            temp.unlink(missing_ok=True)
    (SCR / f"failed{r.Index}").touch()


if __name__ == "__main__":
    with ThreadPoolExecutor(max_workers=2) as workers:
        list(workers.map(download, queue().itertuples()))
