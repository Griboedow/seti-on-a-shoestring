"""Acquire the six specified Dwingeloo filterbanks, retaining provenance."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import time
import requests
import pandas as pd
import sys

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
BASE = "https://data.camras.nl/pulsars/"
NAMES = {"B0329+54": ("01-19-11:48:06", "02-06-10:27:30", "02-28-13:38:10"),
         "B2111+46": ("01-19-20:20:59", "01-28-13:06:10", "01-28-13:13:50")}
SIZE = 328124928+359


def get(path, url):
    if not path.exists():
        tmp = path.with_suffix(".part")
        for trial in range(5):
            try:
                with requests.get(url, stream=True, timeout=(15, 75)) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as out:
                        for b in r.iter_content(2**20):
                            out.write(b)
                if tmp.stat().st_size != SIZE:
                    raise IOError(f"Unexpected size {tmp.stat().st_size}")
                tmp.replace(path)
                break
            except OSError:
                if trial == 4:
                    raise
                time.sleep(2**trial)
    assert path.stat().st_size == SIZE
    with path.open("rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def retrieve(key):
    source, visit = key
    date = "2018-"+NAMES[source]["ABC".index(visit)]
    stem = f"{date}_{source}".replace(":", "%3A")
    hdr = SCR/(source+visit+".txt")
    if not hdr.exists():
        r = requests.get(BASE+stem+".txt", timeout=35)
        r.raise_for_status()
        hdr.write_bytes(r.content)
    def val(k):
        return float(next(t.split(": ")[-1] for t in hdr.read_text().splitlines() if t.startswith(k)))
    assert val("Header size") == 359 and val("Number of channels") == 256
    assert val("Number of bits") == 16 and val("Number of samples") == 640869
    url = BASE+stem+".fil"
    result = dict(source=source, visit=visit, observer="TJD" if date[5:10] == "01-28" else "CB+TJD",
                  url=url, seconds=val("Sample time")*1e-6, first_mhz=val("Frequency of channel"),
                  step_mhz=val("Channel bandwidth"), period=val("Folding period"),
                  dm=val("Folding dispersion"), header_hash=hashlib.sha256(hdr.read_bytes()).hexdigest(),
                  sha256=get(SCR/(source+visit+".fil"), url))
    print(source, visit, result["first_mhz"], flush=True)
    return result


def fetch(visit):
    SCR.mkdir(parents=True, exist_ok=True)
    with ThreadPoolExecutor(max_workers=2) as pool:
        table = pd.DataFrame(pool.map(retrieve, [(s, visit) for s in NAMES]))
    out = HERE/(visit+"_files.csv")
    if out.exists():
        pd.testing.assert_frame_equal(pd.read_csv(out), table)
    else:
        table.to_csv(out, index=False, lineterminator="\n")


if __name__ == "__main__":
    for visit in sys.argv[1:]:
        assert visit in "ABC"
        fetch(visit)
