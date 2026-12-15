"""Cache and verify public supplements. Read numerical data only, never execute the demo."""
from pathlib import Path
import hashlib

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41467-025-60725-1/MediaObjects/"
ITEMS = {
    "source.xlsx":("41467_2025_60725_MOESM5_ESM.xlsx",7978755,
                   "7986470a44e52d0e3a3f6880699139225fd5cf275054e2b934a73ed09f53f276"),
    "demo.zip":("41467_2025_60725_MOESM3_ESM.zip",1312587,
                "d3c6402c93953f02e6c080a88f9822510cad6e8ad79248ab08b0010baec419a6"),
}


def fetch(name,online=False):
    key,size,sha = ITEMS[name]
    f = SCR/name
    if online and not f.exists():
        import requests
        r = requests.get(URL+key,timeout=90)
        r.raise_for_status()
        assert len(r.content)==size and hashlib.sha256(r.content).hexdigest()==sha
        f.parent.mkdir(exist_ok=True)
        f.write_bytes(r.content)
    assert f.stat().st_size==size and hashlib.sha256(f.read_bytes()).hexdigest()==sha
    return f


if __name__=="__main__":
    for key in ITEMS:
        print(fetch(key,True))
