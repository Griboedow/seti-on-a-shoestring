"""Reduce four unused ranges on the same spacecraft pass."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"plateau_radio"))
import study
from capture import archive

WINDOWS={"t2245":(22*3600+45*60,513),"t2315":(23*3600+15*60,513)}


def pin(name):
    for k,digest in json.loads((HERE/(name+".json")).read_bytes()).items():
        b=(HERE/k).read_bytes()
        if not k.endswith((".npz",".png")):
            b=b.replace(b"\r\n",b"\n")
        assert hashlib.sha256(b).hexdigest()==digest,k


def verify_ranges():
    times=[(81000,16),(81060,128),(84600,128),(85200,256),(85740,513),*WINDOWS.values()]
    ordered=sorted(times)
    assert all(t+n<=u for (t,n),(u,m) in zip(ordered,ordered[1:]))
    archive.TIMES.update(WINDOWS)
    for name in WINDOWS:
        record=json.loads((HERE/(name+"_ranges.json")).read_bytes())
        for item,station in zip(record,archive.FILES,strict=True):
            assert all(item[k]==v for k,v in archive.spec(name,station).items())
            assert len(item["sha256"])==64


def load_raw(online):
    old=archive.HERE,archive.SCR
    archive.TIMES.update(WINDOWS)
    try:
        archive.HERE,archive.SCR=HERE,HERE/"scratch"
        for name in WINDOWS:
            matrix=archive.read(name,online)
            assert matrix.shape==(2,513,1000)
            p=archive.power(matrix[:,0])
            hz=archive.frequency(p)
            a=archive.mix(matrix[:,1:],hz[:,None],5)
            b=archive.mix(matrix[:,1:],hz[:,None]+100,10)
            dst=HERE/(name+".npz")
            if online and not dst.exists():
                np.savez_compressed(dst,pilot=p,clean=a,guard=b)
            with np.load(dst,allow_pickle=False) as data:
                for k,r in zip(("pilot","clean","guard"),(p,a,b),strict=True):
                    np.testing.assert_allclose(data[k],r,atol=1e-5,rtol=2e-6)
            print(name,"header and reduction check passed",flush=True)
    finally:
        archive.HERE,archive.SCR=old
    verify_ranges()


if __name__=="__main__":
    pin("design")
    pin("acquisition")
    load_raw("--fetch" in sys.argv)
