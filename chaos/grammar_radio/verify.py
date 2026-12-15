"""Offline checks for the radio trajectory search and its single revision."""
from collections import Counter
import json
import numpy as np
from acquire import HERE, BASE, NEW, inputs
from grammar import shuffle, contexts, scores, final, WIDTHS, DEPTHS
from search import locked
from simulate import draw_symbols, totals, CASES
from revise import hashes, totals as revised_totals, NEW_CASES
from recheck_fetch import TIMES, rows

read = lambda file: inputs.read(HERE/file)


def observations():
    locked()
    assert hashes() == json.loads((HERE/"revision_lock.json").read_text())
    old = set(inputs.collect.WINDOWS)
    for name, key in [("gj180_manifest.csv","windows"), ("blind_radio/new_manifest.csv","blocks"),
                      ("joint_radio/manifest.csv","blocks")]:
        old.update(int(x) for r in inputs.read(BASE/name) for x in r[key].split())
    assert old.isdisjoint((*NEW,*TIMES)) and set(NEW).isdisjoint(TIMES)
    later = [r for r in inputs.schedule() if r["scan"] >= 2]
    for f, items, times in (("manifest.csv", later, NEW), ("recheck_manifest.csv", rows(), TIMES)):
        for r, s in zip(read(f), items, strict=True):
            assert (r["key"], r["md5"]) == (s["key"], s["md5"])
            assert tuple(map(int, r["blocks"].split())) == times
            assert float(r["dt"]) == inputs.collect.DT
    models = json.loads((HERE/"models.json").read_text())
    val = read("validation.csv")
    assert len(models) == len(val) == 896
    assert sum(m is not None for m in models) == 824
    for i, (fit, r, a) in enumerate(zip(models, val, read("forecast.csv"), strict=True)):
        assert all(r[k] == v for k,v in a.items())
        assert (int(r["group"]), int(r["tile"])) == divmod(i, 32)
        if fit:
            w,k,h = (int(r[j]) for j in ("width","alphabet","depth"))
            assert w in WIDTHS and h in DEPTHS[k]
            assert np.shape(fit["counts"]) == (k**h,k)
        ok = all(r[t+"_rate"] for t in "abc")
        assert int(r["usable"]) == int(ok)
        if ok:
            for t in "abc":
                v = {k:float(r[t+"_"+k]) for k in ("rate","control","terms","bits","margin","first")}
                assert v["first"]+1e-10 >= v["rate"]
                assert abs(v["rate"]*v["terms"]-v["bits"]) < 1e-8
                assert v["margin"] == v["rate"]-max(0.,v["control"])
            assert float(r["weakest"]) == min(float(r[t+"_margin"]) for t in "abc")
        pre = ok and float(r["weakest"]) >= .02 and min(float(r[t+"_bits"]) for t in "bc") >= 20
        assert int(r["preliminary"]) == pre and int(r["retained"]) == final(dict(r,preliminary=pre))
    assert sum(int(r["usable"]) for r in val) == 758
    assert [i for i,r in enumerate(val) if int(r["preliminary"])] == [801]
    assert int(val[801]["retained"]) == 1
    assert len({r["star"] for r in val if int(r["usable"])}) == 20
    repeat = read("recheck.csv")
    assert len(repeat) == 18 and all(float(r["frame"]) >= 8 for r in repeat)
    for r in repeat:
        yes = (int(r["scan"])%2 == 0 and bool(r["bits"]) and float(r["margin"]) >= .02 and
               float(r["bits"]) >= 20 and int(r["spectrum_ge"])+int(r["pairs_ge"]) == 0)
        assert bool(int(r["passes"])) == yes
    assert Counter(int(r["group"]) for r in repeat if int(r["passes"])) == {25:2,22:3}
    assert [int(r["lag"]) for r in read("profile.csv")] == [13]*6
    print("758 covered cells, original survivor and all 18 follow-up scans checked")


def injections():
    for table, summary, cases, total in [("trials.csv","recovery.csv",CASES,totals),
                    ("revised_trials.csv","revised_counts.csv",NEW_CASES,revised_totals)]:
        trials = read(table)
        keys = {(g,(5*g+i)%32,m,a) for g in range(28) for i in (1,9,17,25) for m,a in cases}
        for r in trials:
            keys.remove((int(r["group"]),int(r["tile"]),r["model"],float(r["rms"])))
            if "primary" in r:
                check_revision(r)
            else:
                assert int(r["retained"]) == final(dict(r,preliminary=int(r["preliminary"])))
        assert not keys
        assert read(summary) == [{k:str(v) for k,v in r.items()} for r in total(trials)]
    sky, = read("retrospective.csv")
    check_revision(sky)
    assert not int(sky["revised"])
    print("Original and revised controls verified")


def check_revision(r):
    yes = int(r["primary"])
    if yes:
        for t in ("b_", "c_"):
            keep = float(r[t+"entropy"]) >= .9 and float(r[t+"peak"]) < .35 and float(r[t+"control"]) < .01
            assert int(r[t+"keep"]) == keep
            yes *= keep
    assert int(r["revised"]) == yes


def numerical():
    rng = np.random.default_rng(9982)
    for k in (2,3,4):
        for h in DEPTHS[k]:
            s = rng.integers(k,size=512)
            z = shuffle(s,rng,k)
            pairs = lambda x: Counter(zip(x[:-1],x[1:]))
            assert pairs(s) == pairs(z) and np.array_equal(s[[0,-1]],z[[0,-1]])
            freq, first, runs = contexts(s[None],h,k)
            naive = np.zeros((k,h,k),int)
            for i in range(h,len(s)):
                length = 1
                while length < h and s[i-length-1] == s[i-1]:
                    length += 1
                naive[s[i-1], length-1, s[i]] += 1
            np.testing.assert_array_equal(naive.ravel(),runs[0])
            assert freq.sum() == first.sum() == runs.sum() == len(s)-h
    s = draw_symbols(rng,3,4096,"ternary")
    assert np.all((s[2:]-s[1:-1]-s[:-2])%3 != 0)
    print("Exact transition preservation, run conditioning and forbidden ternary transitions verified")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    numerical()
    observations()
    injections()
