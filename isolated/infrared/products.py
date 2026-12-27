"""Look up SPOC version stamps from publicly listed product names."""

import re
import time
import xml.etree.ElementTree as ET

import pandas as pd
import requests

from common import SCR, log, write

AWS = "https://stpubdata.s3.amazonaws.com/"


def inventory():
    products = []
    for sec in range(1, 82):
        path = SCR / f"s{sec:03d}.xml"
        if not path.exists():
            params = {"list-type": 2, "prefix": f"tess/public/tid/s{sec:04d}/", "max-keys": 800}
            for pause in [1.0, 5.0, 20.0]:
                time.sleep(pause)
                try:
                    r = requests.get(AWS, params=params, timeout=40)
                    r.raise_for_status()
                    path.write_bytes(r.content)
                    break
                except requests.RequestException:
                    pass
        names = [entry.text for entry in ET.fromstring(path.read_bytes()).findall(".//{*}Key")]
        parts = [
            re.search(r"/tess(\d{13})-s(\d{4})-(\d{16})-(\d{4})-s_lc.fits$", name) for name in names
        ]
        versions = {(int(p[1]), int(p[4])) for p in parts if p and int(p[2]) == sec}
        if len(versions) != 1:
            log(sec, names[:2])
        assert len(versions) == 1
        prefix, suffix = versions.pop()
        products.append({"sector": sec, "prefix": prefix, "suffix": suffix})
    write(pd.DataFrame(products), "versions.csv")


def key(tic, sector, ver, kind="lc"):
    tag = f"{tic:016d}"
    row = ver.loc[sector]
    name = f"tess{int(row.prefix)}-s{sector:04d}-{tag}-{int(row.suffix):04d}-s_{kind}.fits"
    return "/".join(
        [f"tess/public/tid/s{sector:04d}"] + [tag[k : k + 4] for k in range(0, 16, 4)] + [name]
    )


if __name__ == "__main__":
    inventory()
