"""Offline replay of two forecasts, missing-slot tests and independent phasor arithmetic."""
import argparse
import csv
import json
from itertools import combinations
import numpy as np
from archive import HERE, STAGES, STRIDE, compile_data, extract
from measure import three, four, run, table
from orientation import audit
from repeat import run_repeat, NEXT
from precision import errors


def close(x, y):
    if isinstance(x,dict):
        assert x.keys()==y.keys()
        for k in x:
            close(x[k],y[k])
    elif isinstance(x,(tuple,list)):
        for a,b in zip(x,y,strict=True):
            close(a,b)
    elif isinstance(x,(np.ndarray,float)):
        np.testing.assert_allclose(x,y,atol=2e-12,rtol=2e-11)
    else:
        assert x==y


def inventory():
    unique, segments, frames = {}, [], 0
    for s, (part, row, n, first) in STAGES.items():
        data = json.loads((HERE/(s+"_ranges.json")).read_text())
        for h in data:
            if h["name"] in unique:
                assert unique[h["name"]] == h
            unique[h["name"]] = h
        assert data[1]["start"]==46080+(row-1)*24620
        assert len(data)==1+n//16
        end = data[1]["start"]
        for h in data[1:]:
            assert h["start"]==end and h["length"]==36*16*STRIDE
            end += h["length"]
        segments.append((part,data[1]["start"],end,first,first+4*n))
        frames += n
    for a,b in combinations(segments,2):
        assert a[-1]<=b[-2] or b[-1]<=a[-2]
        assert a[0]!=b[0] or a[2]<=b[1] or b[2]<=a[1]
    assert len(unique)==53 and sum(h["length"] for h in unique.values())==709194240
    assert frames==800 and set(STAGES)==set(["pilot",*"ABCDEF"])


def oscillator(den, gain, twice=False):
    """Use random wrapped trajectories instead of adding a residual response."""
    rng = np.random.default_rng([812,den,gain+2,int(twice)])
    angle, dc, origin, slope = rng.uniform(-np.pi,np.pi,(4,2,1,32))
    s = np.array([1,-1])[:,None,None]
    z = []
    for i in range(4):
        z.append(np.exp(1j*(angle+origin+slope*i)))
        kick = (1+int(twice))*s*np.pi/den if i==int(gain!=1) else 0
        angle = (gain*(angle+kick)+dc)%(2*np.pi)
    return z


def response(q, den, label):
    gain = {"passive":1,"twice_passive":1,"reversal":-1}.get(label,-2)
    a = oscillator(den,gain,label=="twice_passive")
    if label.startswith("fraction_"):
        frac = float(label.split("_")[1])
        sign = np.array([1,-1])[:,None,None]
        # Only the last retained exposure contains the doubler's response.
        a[3] = a[3]*(frac+(1-frac)*np.exp(-4j*np.pi*sign/den))
    p,b,c,d = [x*y for x,y in zip(a,q)]
    if gain==-1:
        return p*b.conj()*c.conj()*d
    value = p*p*b.conj()**3*d
    return value.conj() if gain==1 else value


def poison(stage, d, raw):
    a = {k:v.copy() for k,v in d.items()}
    a["products"][2::4] = complex(np.nan,np.nan)
    a["valid"][2::4] = False
    close(three(d),three(a))
    if raw:
        t, v = extract(stage)
        v[2::4] = np.nan
        center = 325 if stage in NEXT else 326
        b = compile_data(stage,t,v,center)
        assert not b["valid"][2::4].any()
        close(three(d),three(b))


def independent(s, d, raw):
    poison(s,d,raw)
    prefix = "repeat_" if s in NEXT else ""
    ts,r,controls,quality = three(d)
    keep,f,w = four(d,ts)
    assert np.array_equal(ts,np.arange(32)) and keep.all() and quality["coverage"]
    x = d["products"][:,:,0,2].T.reshape(2,32,4)
    q = np.moveaxis(x/abs(x),-1,0)
    a,b,c,h = q
    v = a*a*b.conj()**3*h
    np.testing.assert_allclose(v,np.exp(1j*r),rtol=0,atol=1e-13)
    np.testing.assert_allclose(a*b.conj()*c.conj()*h,np.exp(1j*f),rtol=0,atol=1e-13)
    np.testing.assert_allclose(a*c.conj()**3*h*h,np.exp(1j*w),rtol=0,atol=1e-13)
    if s in NEXT:
        q = q.conj()
    with (HERE/(prefix+"sensitivity.csv")).open() as fp:
        rows = [z for z in csv.DictReader(fp) if z["stage"]==s]
    assert len(rows)==40
    for z in rows:
        signed = response(q,int(z["divisor"]),z["model"]).imag
        ok = (signed>=0)==np.array([True,False])[:,None,None]
        both = ok.all(axis=1)
        assert int(z["jb"])==ok[:,0].sum() and int(z["wb"])==ok[:,1].sum()
        assert int(z["joint"])==both.sum() and int(z["both_inputs"])==both.all(axis=0).sum()
        assert int(z["agree"])==(ok[:,0]==ok[:,1]).sum()
    with (HERE/(prefix+"sky.csv")).open() as fp:
        sky = [z for z in csv.DictReader(fp) if z["stage"]==s and z["track"]=="line"]
    for row in sky:
        n = int(row.get("divisor",32))//4
        np.testing.assert_allclose(-(v**n).real.mean(axis=1),
                                   [float(row[k]) for k in ("shape_jb","shape_wb")],atol=2e-12)
        for label in (-1,1):
            np.testing.assert_allclose((v*np.exp(1j*label*np.pi/n))**n, -(v**n),atol=1e-12)


def check_matrices():
    # An uncalibrated point component through two independent diagonal Jones matrices.
    rng = np.random.default_rng(15281)
    for _ in range(64):
        v = rng.uniform(-.4,.4)
        p = .75*np.exp(1j*rng.uniform(-np.pi,np.pi))
        source = np.array([[1+v,p],[p.conjugate(),1-v]])
        a,b = [np.diag(row) for row in rng.normal(size=(2,2))+1j*rng.normal(size=(2,2))]
        m = (a @ source @ b.T.conj()) * np.exp(1j*rng.uniform(-np.pi,np.pi))
        rr,rl,lr,ll = m.ravel()
        est = np.array([rl*ll.conjugate()+rr*lr.conjugate(),rl*rr.conjugate()+ll*lr.conjugate()])
        exact = np.array([(j @ source @ j.T.conj())[0,1] for j in (a,b)])
        np.testing.assert_allclose(np.angle(est/exact),0.,atol=1e-13)


def verify(raw=False):
    first, summary = run(raw=raw)
    close(summary,json.loads((HERE/"checks.json").read_text()))
    old = audit(raw=raw)
    later, checks = run_repeat(raw=raw)
    close(checks,json.loads((HERE/"repeat_checks.json").read_text()))
    assert not summary["native"] and checks["qualified"]
    assert all(not x["native"] for x in checks["shared_tests"].values())
    assert all(not x["passed"] for x in old)
    estimated = list(errors())
    table("precision.csv",estimated,False)
    with (HERE/"repeat_orientation.csv").open() as fp:
        rows = old+list(csv.DictReader(fp))
    for r, e in zip((r for r in rows if int(r["offset"])==0),estimated,strict=True):
        assert r["stage"]==e["stage"] and r["site"]==e["site"]
        np.testing.assert_allclose(float(r["opposite_deg"]),e["slot_rms_deg"],atol=1e-13)
    inventory()
    check_matrices()
    for stage,d in {**first,**later}.items():
        independent(stage,d,raw)
    print("Validated 192 packets, 240 response settings, both orientations and all missing-slot checks",
          "including 28,800 original FITS-IDI rows" if raw else "offline")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw",action="store_true")
    verify(ap.parse_args().raw)
