"""Download only the calibrated NRT release bundle and verify its immutable contents."""
import hashlib
import json
from time import sleep
import requests
from intensity import HERE, SCR, FILE, TOTAL, MD5

URL = "https://zenodo.org/api/records/10552561/files/nrt_data.tar.gz/content"


def fetch(out):
    size = 8*1024**2
    for start in range(0,TOTAL,size):
        stop = min(start+size,TOTAL)-1
        for trial in range(6):
            try:
                with requests.get(URL,headers={"Range":f"bytes={start}-{stop}",
                        "Accept-Encoding":"identity"},timeout=(15,80)) as res:
                    res.raise_for_status()
                    if (res.status_code!=206 or
                        res.headers.get("Content-Range")!=f"bytes {start}-{stop}/{TOTAL}"):
                        raise IOError("Mismatched Zenodo range")
                    block = res.content
                    if len(block)!=stop-start+1:
                        raise IOError("Incomplete range")
                    break
            except (OSError,requests.RequestException):
                if trial==5:
                    raise
                sleep(2**trial)
        out.write(block)
        print(stop+1,TOTAL,flush=True)


def check(p):
    assert p.stat().st_size==TOTAL
    meta = json.loads((HERE/"archive.json").read_text())
    for alg,want in (("md5",MD5),("sha256",meta["B1"]["archive"])):
        with p.open("rb") as f:
            assert hashlib.file_digest(f,alg).hexdigest()==want


def main():
    SCR.mkdir(parents=True,exist_ok=True)
    if not FILE.exists():
        p = SCR/"download.tmp"
        with p.open("wb") as out:
            fetch(out)
        check(p)
        p.rename(FILE)
    check(FILE)
    print("Verified NRT archive length, release MD5 and local SHA-256.")


if __name__=="__main__":
    main()
