"""Use the existing header checks on an independent 513-second PDS interval."""
from pathlib import Path
import hashlib
import json
import sys
import numpy as np

HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parent/"spacecraft_gap"))
import archive

FIRST=23*3600+49*60
KEY="train"


def pin(name):
    for k,h in json.loads((HERE/(name+".json")).read_bytes()).items():
        b=(HERE/k).read_bytes()
        if not k.endswith((".npz",".png")):
            b=b.replace(b"\r\n",b"\n")
        assert hashlib.sha256(b).hexdigest()==h,k


def spec():
    archive.TIMES[KEY]=(FIRST,513)
    return [archive.spec(KEY,k) for k in archive.FILES]


def raw(online):
    old=archive.HERE,archive.SCR
    try:
        archive.HERE,archive.SCR=HERE,HERE/"scratch"
        spec()
        return archive.read(KEY,online)
    finally:
        archive.HERE,archive.SCR=old


def capture(online):
    pin("design")
    pin("model")
    x=raw(online)
    assert x.shape==(2,513,1000)
    pilot=archive.power(x[:,0])
    hz=archive.frequency(pilot)
    clean=archive.mix(x[:,1:],hz[:,None],5)
    guard=archive.mix(x[:,1:],hz[:,None]+100,10)
    path=HERE/"integrals.npz"
    if online and not path.exists():
        np.savez_compressed(path,pilot=pilot,clean=clean,guard=guard)
    with np.load(path,allow_pickle=False) as b:
        for k,r in zip(("pilot","clean","guard"),(pilot,clean,guard),strict=True):
            np.testing.assert_allclose(r,b[k],atol=1e-5,rtol=2e-6)
    print("Verified",2*513,"headers and",x.size,"complex samples.")


if __name__=="__main__":
    capture("--fetch" in sys.argv)
