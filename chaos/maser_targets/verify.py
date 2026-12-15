"""Offline checks. Optional --raw and --catalog only read pre-existing local caches."""
import argparse
import math
import re
import numpy as np
from source import (FS, STEPS, SETS, TARGETS, read, jobs, offsets, path, sha, header, decode)
from scout import (locked, select, accepted, FREQ, guards, geometry, probe, confirm)
from inventory import reserve, summaries, aliases, GROUPS, QUERIES, ALIASES


def equal(a,b):
    if str(a)!=str(b):
        assert math.isclose(float(a),float(b),rel_tol=3e-6,abs_tol=1e-8),(a,b)


def compare(expected,actual):
    assert len(expected)==len(actual)
    for x,y in zip(expected,actual):
        assert x.keys()==y.keys()
        for k in x:
            equal(x[k],y[k])


def ranges(raw):
    claims=read("reserve.csv")
    compare(claims,list(reserve()))
    assert set(TARGETS)=={int(x["id"]) for x in claims}
    total=0
    for stage in SETS:
        rows=read(stage+"_ranges.csv")
        assert len(rows)==len(list(jobs(stage)))==88
        for line,(r,k,c) in zip(rows,jobs(stage)):
            start,end=offsets(r,k,c)
            assert (r["id"],k,c,start,end)==(line["id"],*(int(line[i]) for i in
                   ("block","channel","start","end")))
            assert 2<=k<=9 and end<offsets(r,10,-1)[0]
            assert re.fullmatch("[0-9a-f]{64}",line["sha256"])
            if c==-1:
                assert int(line["pktidx"])==k*(16384 if int(r["node"])==4 else 16144)
            else:
                assert not line["pktidx"]
            total+=end-start+1
            if raw:
                data=path(r,k,c).read_bytes()
                assert len(data)==end-start+1 and sha(data)==line["sha256"]
                if c==-1:
                    assert int(line["pktidx"])==header(r,k,data)
    assert total==91725824


def ratios(row):
    for prefix in ("","other_"):
        value=2*float(row[prefix+"power"])/(float(row[prefix+"ref1"])+float(row[prefix+"ref2"]))
        equal(value,row[prefix+"contrast"])
    equal(float(row["contrast"])/float(row["other_contrast"]),row["relative"])
    return accepted({k:float(row[k]) for k in ("contrast","relative")})


def curves(bank):
    data=read("coherence.csv")
    assert len(data)==1280
    d={(r["line"],r["band"],int(r["pol"]),int(r["lag"])):r for r in data}
    checks=read("results.csv")
    assert len(checks)==len(bank)==5
    for f,row in zip(bank,checks):
        label=f["line"]
        assert row["line"]==label
        ok=ratios(row)
        assert int(row["usable"])==int(ok and f["early_ok"])
        for band in ("on","other","side1","side2"):
            for pol in (0,1):
                values=[]
                for k in range(1,33):
                    line=d[label,band,pol,k]
                    equal(line["us"],k*STEPS/FS*1e6)
                    assert int(line["terms"])==4*((2048 if f["node"]==4 else 2018)-k)
                    values.append(float(line["correlation"]))
                    assert 0<=values[-1]<=1
                equal(row[f"{band}_{pol}"],values[0])
                if band=="on":
                    half=next((k*STEPS/FS*1e6 for k,x in enumerate(values,1)
                               if x<values[0]/2),">2796")
                    equal(row[f"half_us_{pol}"],half if values[0]>.1 else "")
    assert [r["line"] for r in checks if int(r["usable"])]==["1665","1667","1720"]


def catalog(full):
    overview,near=read("inventory.csv"),read("nearest.csv")
    named=read("aliases.csv")
    assert [r["label"] for r in named]==list(ALIASES)
    assert all(int(r["records"])==int(r["raw"])+int(r["hdf5"])==len(r["ids"].split()) for r in named)
    assert [int(r["raw"]) for r in named]==[4]+[0]*8
    assert [x["query"] for x in overview]==list(QUERIES)
    assert [int(r["files"]) for r in overview]==[5256,1726,1308,1647,282,0,0,8942]
    assert len(near)==3*len(GROUPS)
    for j in range(0,len(near),3):
        triple=near[j:j+3]
        assert [x["rank"] for x in triple]==["1","2","3"]
        assert len({x["target"] for x in triple})==3
        assert sorted(triple,key=lambda x:float(x["arcmin"]))==triple
        for r in triple:
            a,b,c,d=map(lambda k:math.radians(float(r[k])),("ra","dec","source_ra","source_dec"))
            arc=math.acos(math.sin(b)*math.sin(d)+math.cos(b)*math.cos(d)*math.cos(a-c))
            assert abs(float(r["arcmin"])-math.degrees(arc)*60)<1e-6
    if full:
        one,two=summaries()
        compare(overview,one)
        compare(near,two)
        compare(named,list(aliases()))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",action="store_true")
    parser.add_argument("--catalog",action="store_true")
    args=parser.parse_args()
    bank=locked()
    ranges(args.raw)
    assert np.allclose(decode(bytes([228]),True),[[3.335875+1j,-1.-3.335875j]])
    assert np.allclose(decode(bytes([1,2,255,254]),False),[[1+2j,-1-2j]])
    rows=read("acquisition.csv")
    assert len(rows)==17
    compare(select(rows),bank)
    for row in rows:
        assert int(row["early_ok"])==int(ratios(row))
        for i,k in zip(guards(int(row["index"])),("mixer_hz","guard1_hz","guard2_hz")):
            equal(FREQ[i],row[k])
    curves(bank)
    catalog(args.catalog)
    if args.raw:
        geo=geometry()
        compare(read("geometry.csv"),geo)
        compare(rows,probe(geo))
        result,curve=confirm(bank)
        compare(read("results.csv"),result)
        compare(read("coherence.csv"),curve)
    print("Verified 6 records, 176 byte ranges, 17 acquisition settings, 5 frozen lines and 1,280 lag values.")
    if args.raw:
        print("Raw SHA-256 digests, packet headers, acquisition and confirmation recomputed.")
    if args.catalog:
        print("Eight archive queries and eight catalogue matches reproduced from local metadata.")


if __name__=="__main__":
    main()
