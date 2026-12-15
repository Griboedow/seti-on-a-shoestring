"""All checks are offline. Use --raw for an independent recomputation from the range cache."""
import math
import argparse
import json
import re
import numpy as np
from parkes import ROOT,CACHE,ROWS,N,IDS,ranges,localpath,read,digest
from measure import collect,summarize
from replicate import frozen,tables,NEW_IDS
from timing import read_blocks,metadata_records
from paper import calibrate,line,markers,sensitivity
from archive import summary


def same(a,b):
    if str(a)!=str(b):
        assert math.isclose(float(a),float(b),rel_tol=1e-7,abs_tol=1e-8),(a,b)


def compare(name,computed):
    stored=read(name)
    assert len(stored)==len(computed),(name,len(stored),len(computed))
    for a,b in zip(stored,computed):
        assert a.keys()==b.keys()
        for k in a:
            same(a[k],b[k])


def history(raw):
    obj=json.loads((ROOT/"published.json").read_bytes())
    if raw:
        assert (CACHE/"wsrc").exists()
        assert obj==markers()
    v,y=calibrate("1720",np.array(obj["window_markers"]["1720"]))
    t,g=calibrate("repeat",np.array(obj["window_markers"]["repeat"]))
    # The repeated markers are another rendering of the original spectrum.
    matched=np.argmin(abs(t[:,None]-v[None,:]),axis=1)
    assert max(abs(v[matched]-t))<.07 and max(abs(y[matched]-g))<.00009
    assert obj["common_markers"]==399 and obj["max_gain_error"]<.00009
    compare("published_response.csv",[line(k,obj["window_markers"][k]) for k in ("1720","1612")])
    compare("sensitivity.csv",sensitivity())
    assert len(read("P470.csv"))==18
    assert len(read("attribution.csv"))==7
    assert sum(int(x["records"]) for x in read("high_resolution.csv") if x["mode"]=="PSR")==2336


def verify_data(raw):
    obs=metadata_records()
    assert [int(r["id"]) for r in obs]==list(IDS)+NEW_IDS
    files=[*read("A_ranges.csv"),*read("B_ranges.csv"),*read("C_ranges.csv"),*read("new_ranges.csv")]
    assert len(files)==14*ROWS*5
    i=0
    size=0
    for r in obs:
        assert .187<abs(float(r["predicted_mhz"])-float(r["first_mhz"]))<.188
        if raw:
            p=CACHE/f"pilot_{r['id']}.hdr"
            assert digest(p.read_bytes())==r["header_sha256"]
            q=p.with_suffix(".freq")
            assert digest(q.read_bytes())==r["frequency_sha256"]
            freq=np.frombuffer(q.read_bytes(),dtype=">f8")
            ch=int(r["channel"])-246000
            assert np.array_equal(freq[ch:ch+N],float(r["first_mhz"])+np.arange(N)/2048)
        for j,k,start,n in ranges(r):
            f=files[i]
            i+=1
            assert (r["id"],j,k,start,start+n-1)==(f["id"],int(f["row"]),f["kind"],int(f["first"]),int(f["last"]))
            assert re.fullmatch("[0-9a-f]{64}",f["sha256"]) and int(f["last"])<int(r["size"])
            size+=n
            if raw:
                b=localpath(r,j,k).read_bytes()
                assert len(b)==n and digest(b)==f["sha256"]
    assert size==315506688
    times=read("timing.csv")
    assert len(times)==14*ROWS
    for i,r in enumerate(obs):
        one=times[i*ROWS:(i+1)*ROWS]
        for j,x in enumerate(one):
            assert x["id"]==r["id"] and int(x["row"])==j and int(x["first"])==37440+279969900*j
            arr=np.array([x[k] for k in ("index","seconds","offset","period")],dtype=">f8")
            assert digest(arr.tobytes())==x["sha256"]
        assert np.allclose([float(x["seconds"]) for x in one],9.977856)
        assert np.all(np.diff([float(x["offset"]) for x in one])>0)
    if raw:
        compare("timing.csv",list(read_blocks(False)))
    print(f"Verified {len(obs)} PSRFITS records, {len(files)} science ranges ({size:,} bytes) and {len(times)} timing rows.")


def outcomes():
    a={r["group"]:r for r in read("gains.csv")+read("new_gains.csv")}
    assert all(float(a[k]["excess"])>0 for k in "ABCDEFG")
    for group in ("BC","screened"):
        assert float(a[group]["excess"])<float(a[group]["threshold"])
    assert int(a["screened"]["files"])==8
    for name,pool,dates,demand,outcome in [("modulation.csv","BC","BC",2,[]),
                                          ("new_modulation.csv","screened","DEFG",3,[1.])]:
        success=[]
        for m in (0.,.01,.1,1.):
            group={r["group"]:r for r in read(name) if float(r["injection"])==m}
            x=group[pool]
            if (min(float(x["recovered"]),float(x["predicted"]))>float(x["threshold"])
                    and sum(float(group[k]["recovered"])>0 for k in dates)>=demand):
                success.append(m)
        assert success==outcome


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",action="store_true")
    parser.add_argument("--catalog",action="store_true")
    args=parser.parse_args()
    frozen()
    history(args.raw)
    verify_data(args.raw)
    for name,input_name,fn in [("folds.npz","observations.csv",summarize),
                              ("new_folds.npz","new_observations.csv",tables)]:
        records=read(input_name)
        with np.load(ROOT/name,allow_pickle=False) as f:
            data=dict(f)
        assert data["gain"].shape==(len(records),56,11)
        assert data["profile"].shape==(len(records),128)
        assert all(np.isfinite(v).all() for v in data.values())
        if args.raw:
            z=collect(records)
            for k,v in z.items():
                np.testing.assert_allclose(data[k],v,rtol=1.e-7,atol=1.e-8)
        for table,rows in fn(data,records).items():
            compare(table,rows)
    if args.catalog:
        assert (CACHE/"all.csv").exists()
        for k,v in summary().items():
            compare(k,v)
    outcomes()
    print("Recomputed both OH fits, pulse and half-cycle screens, timing contrasts and all alternation tests.")
    if args.raw:
        print("Replayed the source figures, all measured weights, scales and channel powers from local files.")


if __name__=="__main__":
    main()
