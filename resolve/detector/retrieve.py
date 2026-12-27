"""Re-use the archived SHA-256 manifest for the two 2010 W2 campaigns."""
from concurrent.futures import ThreadPoolExecutor
from hashlib import sha256
from pathlib import Path
import time

import pandas as pd
import requests

ROOT = Path(__file__).resolve().parent
SCR = ROOT/"scratch"
PRIOR = ROOT.parents[1]/"wings"
FRAMES = pd.read_csv(PRIOR/"frames.csv")
FILES = pd.read_csv(PRIOR/"downloads.csv")
FILES = FILES[FILES.name.str.contains("-w2-")]
assert len(FILES)==56 and len(FRAMES)==28


def fetch(row):
    p = SCR/row.name
    if not p.exists():
        for wait in [0,5,20]:
            time.sleep(wait)
            try:
                reply = requests.get(row.url,timeout=(20,120))
                reply.raise_for_status()
                assert sha256(reply.content).hexdigest()==row.sha256
                p.write_bytes(reply.content)
                break
            except (requests.RequestException,AssertionError) as err:
                print(row.name,str(err)[:160],flush=True)
                if wait==20:raise
    assert sha256(p.read_bytes()).hexdigest()==row.sha256


if __name__=="__main__":
    SCR.mkdir(exist_ok=True)
    with ThreadPoolExecutor(2) as pool:
        list(pool.map(fetch,FILES.itertuples()))
    print("Verified",len(FILES),"files")
