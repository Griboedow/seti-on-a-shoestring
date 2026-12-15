"""Offline audit of the raw-window selection, fitted branches and calibration."""
import json
import numpy as np
from acquire import HERE, NEW, inputs
from search import locked
from receiver import posterior, design, extract, learn, score, repetition, Train, prepare, valid
from inject import CASES, totals, pulse_sequence, parameters, add
from brightness import SETTINGS, hashes

read = lambda file: inputs.read(HERE/file)


def numeric():
    knots = np.array([-.3,.5,1.3,-1.7])
    t = np.linspace(-.2,1.2,41)
    np.testing.assert_allclose(design(t,len(knots))@knots,
                               np.interp(t,np.linspace(0,1,len(knots)),knots))
    p,ll = posterior(t,.1,.047)
    expected = sum(.475*np.exp(-.5*((t+a)/.047)**2)/(.047*np.sqrt(2*np.pi)) for a in (-.1,.1))
    np.testing.assert_allclose(2**ll,expected+.05/1.4)
    np.testing.assert_allclose(p.sum(axis=1),expected/(expected+.05/1.4))
    scan = []
    for i in range(4):
        t,z,bits = pulse_sequence([24,i],.43,"driven",.12)
        u = (z-.25)/.75
        f = np.minimum(u[:-1]/.43,(1-u[:-1])/.57)
        np.testing.assert_allclose(u[1:],.76*f+.24*bits[1:], atol=1e-14)
        scan.append(Train(t,z))
    model = learn(prepare(scan[:2]))
    r = score(prepare(scan[2:]), model)
    assert r["gain"] > .1 and r["passed"] and repetition(scan[2:], model) < .35
    x = np.random.default_rng(2027).poisson(1.0,size=(2048,16)).astype(float)+8
    v, (pos, _) = add(x,[4711],.41,"driven",.12,32)
    assert np.all(v >= x) and np.all(v <= 255)
    detected = extract(v)
    assert np.mean(np.min(abs(pos[:,None]-detected.t),axis=1)<=2) > .95
    print("Interpolation, densities, recurrence and independent pulse example verified")


def check_decision(r):
    preliminary = int(r["preliminary"])
    if preliminary:
        assert all(0 <= int(r[k]) <= 99 for k in ("ge_b","ge_c"))
    passed = preliminary and (int(r["ge_b"]) == int(r["ge_c"]) == 0)
    assert int(r["passed"]) == passed
    assert int(r["irregular"]) == (passed and max(float(r["ac_b"]),float(r["ac_c"])) < .35)


def observations():
    locked()
    scans = inputs.schedule()
    files = read("manifest.csv")
    assert len(files) == len({r["sha256"] for r in files}) == 112
    for m,s in zip(files,[r for r in scans if r["scan"]>=2],strict=True):
        assert tuple(map(int,m["blocks"].split())) == NEW
        assert (s["key"],s["md5"]) == (m["key"],m["md5"])
        assert float(m["dt"]) == inputs.collect.DT
    models = json.loads((HERE/"models.json").read_text())
    out = read("validation.csv")
    assert len(out) == 896
    for i,(r,f,m) in enumerate(zip(out,read("forecast.csv"),models,strict=True)):
        g,t = divmod(i,32)
        assert all(r[k]==v for k,v in f.items())
        assert (int(r["group"]),int(r["tile"]),r["star"]) == (g,t,scans[6*g]["star"])
        assert bool(m) == bool(int(r["train_usable"]))
        for key in ("train","a","b","c","off_a","off_b","off_c"):
            if int(r[key+"_usable"]):
                assert int(r[key+"_pairs"])>=48
            if not m or not int(r[key+"_usable"]):
                assert r[key+"_passed"]==""
                continue
            v = lambda k: float(r[key+"_"+k])
            assert abs(v("sep")-m[0]["offset"]/m[0]["sigma"]) < 1e-10
            assert abs(v("gain")-min(v("single"),v("linear"))) < 1e-10
            assert int(v("passed")) == (v("gain")>=.1 and v("sep")>=1.5 and v("bend")>=.06 and v("bins")>=3)
        ok = min(int(r[f"windows{i}"]) for i in range(6))>=3
        assert int(r["covered"]) == ok
        sufficient = ok and all(int(r[k+"_usable"]) for k in ("train","a","b","c"))
        assert int(r["feasible"]) == sufficient
        target = all(int(r[k+"_passed"] or 0) for k in ("train","a","b","c"))
        off = any(int(r[k+"_passed"] or 0) for k in ("off_a","off_b","off_c"))
        assert int(r["preliminary"]) == (sufficient and target and not off)
        check_decision(r)
    print("Scan, source and score audit", {k:sum(int(r[k]) for r in out)
                                            for k in ("covered","feasible","passed","irregular")})


def injections():
    expected = {(g,(9*g+j)%32,name,a,d) for g in range(28)
                for j in (0,8,16,24) for name,a,d in CASES}
    data = read("trials.csv")
    for r in data:
        g,t = int(r["group"]),int(r["tile"])
        expected.remove((g,t,r["model"],int(r["amplitude"]),float(r["offset"])))
        assert parameters(g,t)==float(r["peak"])
        assert 0<=int(r["correct"])<=int(r["matched"])
        assert int(r["preliminary"])<=int(r["feasible"])<=int(r["covered"])
        check_decision(r)
    assert not expected
    assert [{k:str(v) for k,v in row.items()} for row in totals(data)] == read("recovery.csv")
    print("Trials and totals verified", len(data))


def brightness():
    assert hashes() == json.loads((HERE/"brightness_lock.json").read_text())
    rows = read("brightness.csv")
    assert len(rows) == 336
    expected = {(g,(9*g+j)%32) for g in range(28) for j in (0,8,16,24)}
    for i in range(0,len(rows),3):
        trial = rows[i:i+3]
        key = (int(trial[0]["group"]),int(trial[0]["tile"]))
        expected.remove(key)
        for r,setting in zip(trial,SETTINGS,strict=True):
            assert (int(r["group"]),int(r["tile"])) == key
            assert (int(r["amplitude"]),float(r["offset"])) == setting
            check_decision(r)
    assert not expected
    print("Paired brightness totals",[sum(int(r["irregular"]) for r in rows[i::3]) for i in range(3)])


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    numeric()
    observations()
    injections()
    brightness()
