"""Acquire six additional subbands without interpreting their numeric payloads."""
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import hashlib
import json
import csv
import sys

HERE = Path(__file__).resolve().parent
SCR = HERE/"scratch"
AGE = HERE.parent/"reference_age"
sys.path.insert(0,str(AGE))
import cache as previous
from cache import src, DATES

BANDS = (302.,311.375,320.75,327.,333.25,342.625,352.,355.125)
KNOWN = previous.FREQS
CHUNKS = 10
NROWS = 641
PLAN = ["protocol.md","ranges.py","../parallel_reference/read.py","../reference_age/ranges.csv",
        "../reference_age/filters.py","../pilot_budget/protocol.md","../pilot_budget/choice.json"]


def pin(name,files,create=False):
    f = HERE/name
    d = {k:hashlib.sha256((HERE/k).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
         for k in files}
    if not f.exists() and create:
        f.write_bytes((json.dumps(d,indent=2)+"\n").encode())
    assert json.loads(f.read_text())==d


def folders(freq):
    src.SCR = previous.SCR if freq in KNOWN else SCR


def acquire(offline=False):
    pin("plan.json",PLAN,True)
    # Earlier compressed blocks and the ZIP directory are shared.
    folders(KNOWN[0])
    previous.manifest(offline)
    directory,members = src.archive(True)
    folders(BANDS[0])
    SCR.mkdir(parents=True,exist_ok=True)
    loc = f"{src.TOTAL-src.TAIL}_{src.TAIL}.bin"
    if not (SCR/loc).exists():
        (SCR/loc).write_bytes((previous.SCR/loc).read_bytes())
    assert src.archive(True)[0]==directory
    jobs = []
    for day in DATES:
        for freq in BANDS:
            if freq in KNOWN:
                continue
            name = f"B1937GPs/B1937GPs_{day}_{freq:.4f}.pb"
            e = members[name]
            assert e.compress_size>CHUNKS*src.CHUNK and e.file_size>NROWS*src.N*16
            jobs.extend((name,e.header_offset+src.CHUNK*i) for i in range(CHUNKS))
    def one(j):
        name,start = j
        return dict(member=name,**src.get(start,src.CHUNK,offline)[0])
    with ThreadPoolExecutor(max_workers=2) as pool:
        rows = []
        for i,r in enumerate(pool.map(one,jobs)):
            rows.append(r)
            if (i+1)%10==0:
                print(i+1,len(jobs),flush=True)
    f = HERE/"ranges.csv"
    if not f.exists():
        with f.open("w",encoding="utf-8",newline="") as stream:
            w = csv.DictWriter(stream,fieldnames=rows[0],lineterminator="\n")
            w.writeheader()
            w.writerows(rows)
    with f.open(encoding="utf-8") as stream:
        assert list(csv.DictReader(stream))==[{k:str(v) for k,v in r.items()} for r in rows]
    print("New subband bytes",sum(r["bytes"] for r in rows))


if __name__=="__main__":
    acquire("--offline" in sys.argv)
