"""Audit new source identities, time splits, spectral cuts and OFF comparisons."""
from intake import HERE,FIELDS,N,STAGES,CHANS,read,sha,jobs,offsets,path,header
from repeat import locked,score,fit
from voltage import LINES
from rules import GAINS,WIDTHS


def check(raw,compare,check_row):
    bank=locked()
    files=read(HERE/"files.csv")
    assert len({r["id"] for r in files})==len({r["md5sum"] for r in files})==len(files)==12
    assert {(r["field"],r["stage"],int(r["node"])) for r in files}=={
        (field,s,n) for field in FIELDS for s in STAGES for n in CHANS}
    size=0
    for s in STAGES:
        for (f,k,ch),r in zip(jobs(s),read(HERE/f"{s}_ranges.csv"),strict=True):
            assert f["url"].endswith(f".{STAGES[s]:04}.raw")
            assert f["target"]=="DIAG_"+f["field"]+("_OFF" if s=="OFF" else "")
            assert f["id"]==r["id"] and (int(r["block"]),int(r["channel"]))==(k,ch)
            first,last=offsets(k,ch)
            assert first==int(r["start"]) and last==int(r["end"])
            size+=last-first+1
            if ch<0:
                assert int(r["pktidx"])==(k+128*STAGES[s])*16384
            if raw:
                b=path(f,k,ch).read_bytes()
                assert sha(b)==r["sha256"]
                if ch<0:
                    header(b,f,k)
    grid=read(HERE/"A_grid.csv")
    spectra={(r["field"],r["stage"],r["line"]):r for r in
             read(HERE/"A_lines.csv")+read(HERE/"B_OFF_lines.csv")}
    assert len(spectra)==24 and len(grid)==320
    for (field,stage,line),r in spectra.items():
        assert float(r["offset"])==bank[field][line]["offset"]
        assert abs(float(r["ratio"])-2*float(r["main_fft"])/(float(r["lower_fft"])+float(r["upper_fft"])))<1.e-10
    keys={(field,line) for field in FIELDS for line in LINES}
    for r in read(HERE/"results.csv"):
        field,line=r["field"],r["line"]
        keys.remove((field,line))
        f=bank[field][line]
        rows=[x for x in grid if x["field"]==field and x["line"]==line]
        assert [(int(a["width"]),int(a["pol"]),int(a["g"])) for a in rows]==[
            (w,p,g) for w in WIDTHS for p in (0,1) for g in GAINS]
        for x in rows+[r]:
            check_row(x)
        best=max(rows,key=lambda a:float(a["margin"]))
        assert all(float(v)==f[k] for k,v in best.items() if k not in ("field","line"))
        assert all(float(r[k])==f[k] for k in ("width","pol","g","theta"))
        assert spectra[field,"B",line]["mixer_hz"]==spectra[field,"OFF",line]["mixer_hz"]
        for s,col in (("A","ratio_a"),("B","ratio_b"),("OFF","off_ratio")):
            assert r[col]==spectra[field,s,line]["ratio"]
        covered=min(float(r[k]) for k in ("ratio_a","ratio_b"))>=1.5
        sims=[x for x in read(HERE/"surrogates.csv") if x["field"]==field]
        assert len(sims)==199 and all(float(x["maximum"])==max(float(x[l]) for l in LINES) for x in sims)
        reached=sum(float(x["maximum"])>=float(r["score"]) for x in sims)
        assert int(r["ge_max"])==reached and int(r["covered"])==covered
        assert int(r["passed"])==(covered and not reached and min(f["margin"],float(r["margin"]))>=0)
    assert not keys
    if raw:
        fit()
        for name,expected in score(bank).items():
            compare(read(HERE/(name+".csv")),expected)
    print("S269 and W75S checked, including matched offset bands and",size,"bytes in 216 ranges.")
