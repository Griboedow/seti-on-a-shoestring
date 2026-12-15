"""Extend only the four compressed prefixes already used for reference ageing."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import sys
import csv

HERE = Path(__file__).resolve().parent
BASE = HERE.parent/"reference_age"
SCR = HERE/"scratch"
sys.path.insert(0,str(BASE))
import cache as previous
from cache import src, DATES, FREQS

CHUNKS = 49
FIRST = 2560
COUNT = 640
TOTAL = FIRST+COUNT+1


def extend(offline=False):
    previous.manifest(offline)
    _,members = src.archive(True)
    jobs = []
    for day in DATES:
        for f in FREQS:
            name = f"B1937GPs/B1937GPs_{day}_{f:.4f}.pb"
            entry = members[name]
            assert entry.compress_size>CHUNKS*src.CHUNK
            assert entry.file_size>TOTAL*src.N*16
            jobs.extend((name,entry.header_offset+src.CHUNK*i)
                        for i in range(previous.CHUNKS,CHUNKS))
    def one(j):
        name,start = j
        return dict(member=name,**src.get(start,src.CHUNK,offline)[0])
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = list(pool.map(one,jobs))
    dest = HERE/"ranges.csv"
    if not dest.exists():
        with dest.open("w",encoding="utf-8",newline="") as stream:
            w = csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    with dest.open(encoding="utf-8") as stream:
        assert list(csv.DictReader(stream))==[{k:str(v) for k,v in r.items()} for r in rows]
    print("New ranges",len(rows),"bytes",sum(r["bytes"] for r in rows),flush=True)


if __name__=="__main__":
    extend("--offline" in sys.argv)
