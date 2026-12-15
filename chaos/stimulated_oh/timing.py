"""Post-measurement audit of integration times from the same public SUBINT rows."""
from concurrent.futures import ThreadPoolExecutor
from parkes import ROOT,CACHE,ROWS,write,read,get,digest
import numpy as np


def metadata_records():
    return read("observations.csv")+read("new_observations.csv")


def rowdata(r,j,b):
    # Check INDEXVAL, TSUBINT, OFFS_SUB and PERIOD. Zeroes are reported as stored.
    values=np.frombuffer(b,dtype=">f8")
    start=37440+j*279969900
    return dict(id=r["id"],row=j,first=start,last=start+31,sha256=digest(b),
                index=values[0],seconds=values[1],offset=values[2],period=values[3])


def read_blocks(download=False):
    for r in metadata_records():
        p=CACHE/f"times_{r['id']}.bin"
        if not p.exists() and download:
            header,url=get(r["url"],0,46080,r["size"])
            assert digest(header)==r["header_sha256"]
            def one(j):
                return get(url,37440+j*279969900,32,r["size"])[0]
            with ThreadPoolExecutor(5) as pool:
                b=header[37440:37472]+b"".join(pool.map(one,range(1,ROWS)))
            p.write_bytes(b)
            print(r["id"],np.unique(np.frombuffer(b,dtype=">f8").reshape(-1,4)[:,1]),flush=True)
        b=p.read_bytes()
        assert len(b)==32*ROWS
        for j in range(ROWS):
            yield rowdata(r,j,b[32*j:32*j+32])


if __name__=="__main__":
    write("timing.csv",list(read_blocks(True)))
