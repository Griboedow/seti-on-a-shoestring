"""Verify the disjoint Parkes byte windows and timing and calibration metadata offline."""
import hashlib
import json
from pathlib import Path
import sys
import warnings
import io
import numpy as np
from astropy.io import fits
import p981 as p
from ranges import HERE, manifest, FIRST
from acquire import SPEC, PLAN, FRAMES, pin, J
from pilot import PILOT, describe, replay
from scout import sweep, fold


def sources():
    groups = {"pilot_ranges":FIRST,"centering":PILOT}
    for key,spins in FRAMES.items():
        groups["ranges_"+key] = [SPEC[n] for n in spins]
    return groups


def measurements():
    out = {}
    for key,jobs in sources().items():
        rows = json.loads((HERE/(key+".json")).read_text())
        timing = sorted((i,base,count) for i,start,n in jobs
                        for r,t,num,base,count in p.spans(i,start,n))
        blocks = sorted((q["file"],q["start"],q["count"]) for q in rows if q["count"]>p.TABLE+p.META)
        assert blocks==timing
        for item in rows:
            i,j = item["file"],item["row"]
            b = item["start"]
            key2 = (i,b)
            if key2 in out:
                assert item==out[key2]
            out[key2] = item
            assert len(item["sha256"])==64 and b+item["count"]<=p.SIZE
    for i in (0,1):
        v = sorted((b,b+r["count"]) for (k,b),r in out.items() if k==i)
        assert all(x[1]<=y[0] for x,y in zip(v,v[1:]))
    return out


def metadata(create=False):
    items = measurements()
    path = HERE/"metadata.npz"
    if create and not path.exists():
        d = {}
        for (i,b),r in items.items():
            if r["count"]>p.TABLE+p.META:
                continue
            j = r["row"]
            f = p.ROOT/(p.name(i)+(".meta" if not j else f".row{j:02d}"))
            d[f"{i}_{j}"] = np.fromfile(f,dtype=np.uint8)
        np.savez_compressed(path,**d)
    with np.load(path) as old:
        for (i,b),r in items.items():
            if r["count"]>p.TABLE+p.META:
                continue
            j = r["row"]
            buf = old[f"{i}_{j}"].tobytes()
            assert len(buf)==r["count"] and hashlib.sha256(buf).hexdigest()==r["sha256"]
            if not j:
                with warnings.catch_warnings():
                    warnings.filterwarnings("ignore",message="File may have been truncated")
                    with fits.open(io.BytesIO(buf)) as f:
                        a = f[0].header
                        h = f["SUBINT"].header
                        assert a["PROJID"]=="P981" and a["SRC_NAME"]=="J0835-4510"
                        assert a["CHAN_DM"]==67.97 and a["STT_IMJD"]==58438
                        assert abs(a["STT_SMJD"]+a["STT_OFFS"]-49591.0000415-i*14.680064)<1.e-7
                        assert h["NSUBOFFS"]==28*i and h["TBIN"]==1.e-6
                        assert h["POL_TYPE"]=="AABBCRCI" and h["TDIM10"]=="(416,4,524288)"
                        assert h["NAXIS1"]==p.STRIDE and f["SUBINT"]._data_offset==p.TABLE
                buf = buf[p.TABLE:]
            freq = np.frombuffer(buf,dtype=">f8",offset=40,count=416)
            assert np.array_equal(freq[J],np.arange(2332,2275,-8))
            weight = np.frombuffer(buf,dtype=">f4",offset=13352,count=416)
            offset,scale = np.frombuffer(buf,dtype=">f4",offset=20008).reshape(2,4,416)
            assert np.all(weight[J]>0) and np.isfinite(offset[:,J]).all()
            assert np.all(scale[:,J]!=0) and np.isfinite(scale[:,J]).all()
    return items


def pilots(raw=False):
    pin("selection.json",PLAN)
    for name,run in (("sweep",sweep),("centering",replay)):
        with np.load(HERE/(name+".npz")) as f:
            if raw:
                for k,v in run().items():
                    np.testing.assert_array_equal(v,f[k])
            if name=="sweep":
                rows = list(fold(f))
                assert len(rows)==12 and abs(rows[0]["phase"]-35216.)<1.
                assert rows[0]["relative"]>50 and rows[6]["relative"]<4
            else:
                q = describe(f)
                assert q.delta.median()==-184 and abs(q.delta).max()==1269


if __name__=="__main__":
    pilots("--raw" in sys.argv)
    out = metadata("--save" in sys.argv)
    print("Unique byte ranges",len(out),"total bytes",sum(x["count"] for x in out.values()))
