"""Only cache compressed prefixes. Interpret no new records during acquisition."""
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
import shutil
import sys
import csv

HERE = Path(__file__).resolve().parent
OLD = HERE.parent/"parallel_reference"
sys.path.insert(0,str(OLD))
import read as src
from fetch import DATES, FREQS

SCR = HERE/"scratch"
src.SCR = SCR
CHUNKS = 40
FIRST = 256
COUNT = 2304
TOTAL = FIRST+COUNT+1


def cached(start,size,offline):
    dest = SCR/f"{start}_{size}.bin"
    previous = OLD/"scratch"/dest.name
    if not dest.exists() and previous.exists():
        shutil.copyfile(previous,dest)
    return src.get(start,size,offline)[0]


def manifest(offline=False):
    SCR.mkdir(parents=True,exist_ok=True)
    tail = cached(src.TOTAL-src.TAIL,src.TAIL,offline)
    directory,members = src.archive(offline=True)
    assert tail==directory
    tasks = []
    for day in DATES:
        for freq in FREQS:
            name = f"B1937GPs/B1937GPs_{day}_{freq:.4f}.pb"
            entry = members[name]
            assert entry.compress_size>CHUNKS*src.CHUNK
            assert entry.file_size>TOTAL*src.N*16
            tasks.extend((name,entry.header_offset+i*src.CHUNK) for i in range(CHUNKS))
    def job(item):
        name,start = item
        return dict(member=name,**cached(start,src.CHUNK,offline))
    out = [dict(member="central directory",**directory)]
    with ThreadPoolExecutor(max_workers=2) as pool:
        for j,r in enumerate(pool.map(job,tasks)):
            out.append(r)
            if (j+1)%10==0:
                print(j+1,len(tasks),flush=True)
    old = {int(r["start"]):r["sha256"] for r in src.records("ranges.csv")}
    assert {r["start"]:r["sha256"] for r in out if r["start"] in old}==old
    f = HERE/"ranges.csv"
    if not f.exists():
        with f.open("w",encoding="utf-8",newline="") as stream:
            w = csv.DictWriter(stream,fieldnames=out[0],lineterminator="\n")
            w.writeheader()
            w.writerows(out)
    with f.open(encoding="utf-8") as stream:
        assert list(csv.DictReader(stream))==[{k:str(v) for k,v in row.items()} for row in out]
    print("Compressed ranges",len(out),"new bytes",sum(r["bytes"] for r in out if r["start"] not in old))


if __name__=="__main__":
    manifest("--offline" in sys.argv)
