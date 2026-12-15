"""Offline accounting. --raw also repeats the search from the cached slices."""
import sys
import numpy as np
from voltage import BASE,BLOCKS,FS,HERE,LINES,N,header,jobs,path,read,sha,spec
from rules import DRAWS,GAINS,WIDTHS,best,coherence,settings,moment,changes
from search import locked,evaluate
from inject import CASES,REPS,STEP,totals,waveform


def compare(rows,expected):
    for r,e in zip(rows,expected,strict=True):
        assert r.keys()==e.keys()
        for k,v in e.items():
            if isinstance(v,str):
                assert r[k]==v
            else:
                assert np.isclose(float(r[k]),v,rtol=1.e-6,atol=2.e-6),(k,r[k],v)


def manifests():
    total=0
    for s in ("A","B"):
        for job,r in zip(jobs(s),read(s+"_ranges.csv"),strict=True):
            for k,v in spec(*job).items():
                assert str(v)==r[k]
            assert len(bytes.fromhex(r["sha256"]))==32
            total+=int(r["end"])-int(r["start"])+1
            if job[-1]<0:
                assert int(r["pktidx"])==job[2]*16384
            if "--raw" in sys.argv:
                b=path(*job).read_bytes()
                assert sha(b)==r["sha256"]
                if job[-1]<0:
                    header(b,*job[:3])
    assert total==75657216


def check_row(r):
    m=lambda k:float(r[k])
    slack=min(m("score")-.15,m("score")-max(m("left"),m("right"))-.10,
              .25-max(m("first"),m("harmonic")))
    assert np.isclose(m("margin"),slack,atol=1.e-10)
    assert int(r["triples"])==len(BLOCKS)*(N//BASE//int(r["width"])-2)


def decisions(bank):
    strengths={}
    for s in "AB":
        for label,r in zip(LINES,read(s+"_lines.csv"),strict=True):
            assert r["stage"]==s and r["line"]==label
            assert np.isclose(float(r["offset"]),bank[label]["offset"],atol=1.e-6)
            value=2*float(r["main_fft"])/(float(r["lower_fft"])+float(r["upper_fft"]))
            assert np.isclose(value,float(r["ratio"]))
            strengths[label,s]=value
        rows=read(s+"_coherence.csv")
        assert len(rows)==40
        lag1=[r for r in read("fixed_band.csv") if r["stage"]==s and r["lag"]=="1"]
        for a,b in zip(lag1,[r for r in rows if r["width"]=="1"],strict=True):
            assert (a["line"],a["pol"])==(b["line"],b["pol"])
            assert all(abs(float(a[k])-float(b[k]))<1.e-12 for k in ("centre","left","right"))
    refs=read("surrogates.csv")
    assert len(refs)==DRAWS
    maximum=[]
    for i,r in enumerate(refs):
        v=max(float(r[l]) for l in LINES)
        assert v==float(r["maximum"]) and int(r["draw"])==i
        maximum.append(v)
    grid=read("A_grid.csv")
    assert len(grid)==160
    good=[]
    for label,b in zip(LINES,read("test.csv"),strict=True):
        f=bank[label]
        x=[r for r in grid if r["line"]==label]
        assert [(int(r["width"]),int(r["pol"]),int(r["g"])) for r in x]==[
                (w,p,g) for w in WIDTHS for p in (0,1) for g in GAINS]
        for r in x+[b]:
            check_row(r)
        a=max(x,key=lambda r:float(r["margin"]))
        assert all(float(v)==f[k] for k,v in a.items() if k!="line")
        assert b["line"]==label and float(b["margin_a"])==f["margin"]
        assert all(float(b[k])==f[k] for k in ("width","pol","g","theta"))
        covered=min(strengths[label,s] for s in "AB")>=1.5
        reached=sum(x>=float(b["score"]) for x in maximum)
        assert reached==int(b["ge_max"]) and int(b["covered"])==covered
        passed=covered and reached==0 and min(f["margin"],float(b["margin"]))>=0
        assert int(b["passed"])==passed and not passed
        if covered:
            good.append(label)
    assert good==["1665","1667","1720"]
    assert len(read("fixed_band.csv"))==256
    assert (HERE/"summary.png").exists()


def challenges():
    trials=read("injections.csv")
    keys={(l,i,*case) for l in LINES for i in range(REPS) for case in CASES}
    for r in trials:
        keys.remove((r["line"],int(r["rep"]),r["law"],int(r["g"]),int(r["amplitude"])))
        gate=min(float(r["margin_a"]),float(r["margin_b"]))>=0
        exact=(r["pol"]=="0" and int(r["width"])==STEP and r["g"]==r["selected_g"])
        assert int(r["gate"])==gate
        assert int(r["recovered"])==(gate and exact and r["law"]=="binary")
    assert not keys
    compare(read("sensitivity.csv"),totals(trials))
    for g in (-2,2):
        z=waveform("1665",0,"A","binary",g)
        u=changes(z)
        v=np.exp(1j*(np.angle(u[...,1:])-g*np.angle(u[...,:-1])-.71))
        np.testing.assert_allclose(v.real,1/np.sqrt(2),atol=1.e-9)
        assert abs(v.mean()-moment(u,g)*np.exp(-.71j))<1.e-10


def raw(bank):
    from bands import build
    from display import points
    fixed=[]
    for stage in "AB":
        lines,data=build(stage,bank if stage=="B" else None)
        compare(read(stage+"_lines.csv"),lines)
        fixed.extend(points(stage,data))
        if stage=="A":
            compare(read("A_grid.csv"),[dict(line=l,**r) for l,z in data.items() for r in settings(z)])
            compare(read("A_coherence.csv"),[r for l,z in data.items() for r in coherence("A",l,z)])
        else:
            refs,coh,tests=evaluate(lines,data,bank)
            compare(read("surrogates.csv"),refs)
            compare(read("B_coherence.csv"),coh)
            compare(read("test.csv"),tests)
    compare(read("fixed_band.csv"),fixed)


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Enable assertions")
    bank=locked()
    manifests()
    decisions(bank)
    challenges()
    if "--raw" in sys.argv:
        raw(bank)
    print("60 archive ranges, 160 settings, four forecasts, 199 null maxima and 320 injection trials checked.")
    if "--raw" in sys.argv:
        print("Recomputed all sky results from byte-verified cached voltages.")
    sys.path.insert(0,str(HERE/"fields"))
    from checks import check
    check("--raw" in sys.argv,compare,check_row)
