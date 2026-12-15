"""Offline numerical checks. --raw also refits every track and replays all injections."""
import argparse
import math
import numpy as np
from archive import FILES,ROOT,limits,local,sha,read,locked
from receiver import SHIFTS,ETAS,metrics,train,evaluate,align_reference
from inject import DEPTH,DELAY,RATE,run


def same(x,y):
    if str(x)!=str(y):
        assert math.isclose(float(x),float(y),rel_tol=1.e-6,abs_tol=1.e-6),(x,y)


def compare(file,items):
    old=read(file)
    assert len(old)==len(items)
    for x,y in zip(old,items):
        assert x.keys()==y.keys()
        for k in x:
            same(x[k],y[k])


def ranges(raw):
    rows=read("A_ranges.csv")+read("BC_ranges.csv")
    assert len(rows)==8
    total=0
    for r in FILES:
        end=-1
        for key in ("header","A","B","C"):
            x,=[z for z in rows if z["pulsar"]==r["pulsar"] and z["key"]==key]
            a,b=limits(r,key)
            assert (int(x["first"]),int(x["last"]))==(a,b)
            assert end<a<=b<r["bytes"] and len(bytes.fromhex(x["sha256"]))==32
            end=b
            total+=b-a+1
            if key=="header":
                assert r["header_sha256"]==x["sha256"]
            if raw:
                content=local(r,key).read_bytes()
                assert len(content)==b-a+1 and sha(content)==x["sha256"]
    assert total==15332992


def screens(bank,arc):
    rows=read("fringes.csv")
    assert len(rows)==18
    order=["z","rms","mirror","symbols","control_symbols","track","controls"]
    with np.load(ROOT/"coefficients.npz",allow_pickle=False) as coeff:
        for i,q in enumerate(bank):
            r=next(r for r in FILES if r["pulsar"]==q["pulsar"])
            same(q["delay_us"],float(q["delay_bin"])*1.e6/r["bandwidth_hz"])
            same(q["rate_mhz"],float(q["rate_bin"])*1.e3/r["step_s"]/r["blocks"]["A"][1])
            for k,window in enumerate("ABC"):
                row=rows[3*i+k]
                assert row["pulsar"]==q["pulsar"] and row["band"]==q["band"] and row["window"]==window
                base="_".join((q["pulsar"],q["band"],window,""))
                vals=[coeff[base+n] for n in order]
                z,rms,opposite,symbols,ref,track,control=vals
                assert len(track)==np.diff(r["blocks"][window])[0]
                weights=np.hanning(len(track))
                np.testing.assert_allclose(z,np.average(track,weights=weights))
                n=6 if r["nfreq"]==1024 else 8
                np.testing.assert_allclose(symbols,track[:len(track)//n*n].reshape(-1,n).mean(axis=-1))
                assert control.shape==(32,) and ref.shape==(len(SHIFTS),len(symbols))
                same(rms,np.sqrt(np.mean(abs(control)**2)))
                for name,val in metrics(vals).items():
                    same(row[name],val)
                if window=="A":
                    assert abs(z.imag)<1.e-8 and z.real>0
                    same(row["visibility"],q["visibility"])
    later=[x for x in rows if x["window"]!="A"]
    compare("alignment.csv",align_reference(later,bank))
    assert [(x["pulsar"],x["band"],x["window"]) for x in later if int(x["steady"])]==[("J0837+0610","2","B")]
    assert not any(int(x["signed"]) for x in later)
    for r in FILES:
        entries=[x for x in arc if x["pulsar"]==r["pulsar"]]
        assert len(entries)==101
        fit,=[x for x in entries if x["selected"]=="1"]
        assert max(float(x["log_contrast"]) for x in entries if x["log_contrast"])==float(fit["log_contrast"])
        for x in read("ridge.csv"):
            if x["pulsar"]==r["pulsar"]:
                same(x["eta"],fit["eta"])
                same(x["ratio"],np.exp(float(x["log_contrast"])))


def injections():
    allrows=read("injections.csv")
    assert len(allrows)==48
    for r in FILES:
        for depth in DEPTH:
            for kind in ("switch","steady","static"):
                group=[x for x in allrows if x["pulsar"]==r["pulsar"] and float(x["contrast"])==depth and x["kind"]==kind]
                assert [x["window"] for x in group]==["B","C"]
                for x in group:
                    matched=abs(float(x["delay_bin"])-DELAY)<.5 and abs(float(x["rate_bin"])-RATE)<.5
                    assert int(x["acquired"])==int(matched)
                    if kind=="switch":
                        assert int(x["signed"])==int(depth>=.3)
                        if depth>=.3:
                            assert matched and int(x["errors"])==0
                    else:
                        assert not int(x["signed"])
                        if kind=="static":
                            assert not int(x["steady"])


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--raw",action="store_true")
    args=parser.parse_args()
    locked()
    ranges(args.raw)
    bank,arc=read("forecasts.csv"),read("curvature_A.csv")
    assert len(bank)==6 and len(arc)==202
    screens(bank,arc)
    injections()
    print("Verified 8 FITS ranges, 6 A forecasts, 12 later checks, 4095 phase translations and 48 injected windows.")
    if args.raw:
        from plot import display
        new,grid=train()
        compare("forecasts.csv",new)
        compare("curvature_A.csv",grid)
        tables,z=evaluate(bank,arc)
        for k,items in tables.items():
            compare(k,items)
        for path,values in (("coefficients.npz",z),("power_map.npz",display())):
            with np.load(ROOT/path,allow_pickle=False) as old:
                for k,v in values.items():
                    np.testing.assert_allclose(old[k],v,rtol=1.e-6,atol=1.e-7)
        compare("injections.csv",run())
        print("Replayed raw spectral data, both curvature searches, all complex forecasts and injection measurements.")


if __name__=="__main__":
    main()
