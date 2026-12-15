"""Typed, read-only import of two published tables and two fixed MATLAB v5 arrays."""
import hashlib
import json
import struct
import zipfile
import zlib

import numpy as np

from retrieve import HERE, SCR, fetch

MODES = ("fixed","mixed")
STATIONS = (0,20,40)
AZIMUTHS = (-40,-20,0,20,40)
SAMPLE = SCR/"records.npz"


def pin(name,files,create=False):
    rec = {k:hashlib.sha256((HERE/k).read_bytes().replace(b"\r\n",b"\n")).hexdigest()
           for k in files}
    f = HERE/(name+".json")
    if create and not f.exists():
        f.write_bytes((json.dumps(rec,indent=2,sort_keys=True)+"\n").encode())
    assert json.loads(f.read_text())==rec


def demo():
    # The source file has a fixed SHA-256. Only parse the two scalar arrays of interest.
    with zipfile.ZipFile(fetch("demo.zip")) as z:
        def array(name):
            b = z.read("Supplementary Software/Demo/"+name+".mat")
            assert b[:10]==b"MATLAB 5.0" and b[126:128]==b"IM" and len(b)<200000
            assert struct.unpack_from("<2I",b,128)==(15,len(b)-136)
            a = zlib.decompress(b[136:])
            assert struct.unpack_from("<2I",a)==(14,len(a)-8)
            assert struct.unpack_from("<2I",a,32)==(1,10000)
            assert a[48:64].rstrip(b"\0").decode()==name
            return a
        i = array("bitstream_8psk")
        t = array("txSig_8psk")
    assert len(i)==10072 and struct.unpack_from("<2I",i,64)==(2,10000)
    assert len(t)==160080 and all(struct.unpack_from("<2I",t,k)==(9,80000) for k in (64,80072))
    ids = np.frombuffer(i,"u1",10000,72)
    s = np.frombuffer(t,"<f8",10000,72)+1j*np.frombuffer(t,"<f8",10000,80080)
    assert np.array_equal(np.unique(ids),np.arange(8))
    assert len(np.unique(s))==8 and all(len(np.unique(s[ids==j]))==1 for j in range(8))
    return ids,s


def workbook():
    import openpyxl
    book = openpyxl.load_workbook(fetch("source.xlsx"),read_only=True,data_only=False)
    try:
        def block(name,m,n):
            sheet = book[name]
            assert sheet.max_row==m and sheet.max_column==n
            return list(sheet.iter_rows(min_row=1,max_row=m,max_col=n,values_only=True))
        main = block("Fig 4c-g",1005,53)
        err = block("Table 1",3005,21)
    finally:
        book.close()
    mode_labels = ("Only focusing patterns","Mixed chaotic patterns")
    stations = ("Legitimate Rx","Eavesdropper 1","Eavesdropper 2")
    symbols = np.empty((2,2,3,1000),complex)
    flags = np.empty((2,2,5,3000),np.uint8)
    for g in range(2):
        assert main[1][7+18*g]==("Fig 4d","Fig 4e")[g]
        assert err[2][1+10*g]=="Experimental setting "+str(g+1)
        for m,name in enumerate(mode_labels):
            for a,k in enumerate(stations):
                start = 7+18*g+6*a
                c = start+4+m
                assert main[2][start]==k and main[3][start+4]=="Constellation diagrams"
                assert main[4][c]==name
                cells = [r[c] for r in main[5:]]
                assert all(isinstance(v,(int,float,str)) for v in cells)
                symbols[g,m,a] = [complex(str(v).replace(" ","").replace("i","j")) for v in cells]
            start = 1+10*g+5*m
            assert err[3][start]==name
            for a,deg in enumerate(AZIMUTHS):
                c = start+a
                assert err[4][c]==f"φ={deg}°"
                raw = [v[c] for v in err[5:]]
                assert all(v in (True,False) for v in raw)
                flags[g,m,a] = raw
                assert flags[g,m,a].sum()==sum(raw)
    assert np.isfinite(symbols).all() and (abs(symbols)>0).all()
    return symbols,flags


def build():
    pin("plan",["protocol.md","source.py","retrieve.py","measure.py"])
    ids,reference = demo()
    symbols,flags = workbook()
    if not SAMPLE.exists():
        np.savez_compressed(SAMPLE,symbols=symbols,flags=flags,ids=ids,reference=reference)
    with np.load(SAMPLE) as f:
        for key,a in zip(("symbols","flags","ids","reference"),(symbols,flags,ids,reference)):
            np.testing.assert_array_equal(f[key],a)
    print("Verified 12000 complex symbols, 60000 binary flags and the ten-thousand-symbol demo.")


if __name__=="__main__":
    build()
