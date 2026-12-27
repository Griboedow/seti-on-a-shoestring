"""Access WISE W3 L1b products at the identical W2 dates."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
import time
import sys
import requests
from field import ROOT,SCR,pd

sys.path.insert(0,str(ROOT.parent/"detector"))
from retrieve import FILES,FRAMES

MARCH=FRAMES.query("run=='four' and scan_id!='02777a'")


def fetch(url):
    name=url.split("/")[-1]
    path=SCR/name
    if not path.exists():
        for wait in [0,5,20]:
            try:
                time.sleep(wait)
                r=requests.get(url,timeout=(20,150))
                r.raise_for_status()
                assert r.content.startswith((b"SIMPLE",b"\x1f\x8b"))
                path.write_bytes(r.content)
                break
            except (requests.RequestException,AssertionError):
                if wait==20:raise
    return dict(name=name,url=url,sha256=sha256(path.read_bytes()).hexdigest())


if __name__=="__main__":
    SCR.mkdir(exist_ok=True)
    urls=[r.url.replace("-w2-","-w3-") for r in FILES.itertuples()
          if r.name[:6] in MARCH.scan_id.values]
    assert len(urls)==26
    with ThreadPoolExecutor(2) as pool:
        data=pd.DataFrame(list(pool.map(fetch,urls)))
    manifest=ROOT/"downloads.csv"
    if manifest.exists():
        pd.testing.assert_frame_equal(data,pd.read_csv(manifest))
    else:
        data.to_csv(manifest,index=False)
