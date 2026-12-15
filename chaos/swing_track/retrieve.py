"""Download the public, coherently dedispersed Nimmo et al. FRB 20221022A recording."""
from pathlib import Path
import hashlib
import json
import sys
import time

import requests

HERE = Path(__file__).resolve().parent
SCRATCH = HERE/"scratch"
NAME = "FRB20221022A_data.h5"
FILE = SCRATCH/NAME
SIZE = 786452480
MD5 = "ab088f9c3fa05ab1f870302c9772da94"
URL = "https://zenodo.org/records/13954067/files/"+NAME+"?download=1"


def check(path):
    assert path.stat().st_size==SIZE
    sha=hashlib.sha256()
    md5=hashlib.md5()
    with path.open("rb") as f:
        for block in iter(lambda:f.read(4<<20),b""):
            sha.update(block)
            md5.update(block)
    assert md5.hexdigest()==MD5
    return dict(url=URL, bytes=SIZE, md5=MD5, sha256=sha.hexdigest())


def obtain():
    if FILE.exists():
        return check(FILE)
    SCRATCH.mkdir(exist_ok=True)
    part=FILE.with_suffix(".partial")
    with requests.Session() as session:
        offset=part.stat().st_size if part.exists() else 0
        while offset<SIZE:
            end=min(SIZE,offset+(16<<20))-1
            for i in range(6):
                try:
                    headers={"Range":f"bytes={offset}-{end}","Accept-Encoding":"identity"}
                    with session.get(URL,headers=headers,stream=True,timeout=(20,90)) as r:
                        r.raise_for_status()
                        assert r.status_code==206
                        assert r.headers["Content-Range"]==f"bytes {offset}-{end}/{SIZE}"
                        data=r.content
                        if len(data)!=end-offset+1:
                            raise IOError("Truncated response")
                    break
                except (requests.RequestException, OSError):
                    if i==5:
                        raise
                    time.sleep(2**i)
            with part.open("ab") as out:
                out.write(data)
            offset=end+1
            print(offset,SIZE,flush=True)
    result=check(part)
    part.rename(FILE)
    return result


if __name__=="__main__":
    meta=obtain() if "--fetch" in sys.argv else check(FILE)
    saved=HERE/"source.json"
    if not saved.exists():
        saved.write_bytes((json.dumps(meta,indent=2)+"\n").encode())
    assert meta == json.loads(saved.read_bytes())
    print(meta)
