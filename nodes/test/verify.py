"""Independent checks for the four scores, including ineligible descriptive ranks."""
import numpy as np
import pandas as pd
from orbit import HERE,DIRS,SPLITS,LIMIT,survey,load,weights,terms,write,checks
from shoulders import summary,detrend
from timing import scored


def compare(row,split,truth):
    qs = load(row.kic,split)
    direct = np.zeros(32)
    norm = np.zeros(32)
    modes = ("median","local_line","bridged_median")
    totals = [survey.Total() for _ in modes]
    for q in qs:
        w = weights(q)
        offsets = survey.offsets(q)
        for method,total in zip(modes,totals):
            flux,_ = detrend(q,method)
            c = terms(q,row,flux)
            total.add(q,w,c,offsets)
            if method!="median":
                continue
            assert np.allclose(flux,survey.residual(q)[0],equal_nan=True)
            valid = np.isfinite(c[0])
            d = c[0]-c[1]-c[2]+c[3]
            for j,s in enumerate(offsets[:len(direct)]):
                v = np.roll(w,s)[valid]
                norm[j] += v@v
                direct[j] += v@d[valid]
    base = totals[0]
    assert np.allclose(base.weight2[:len(direct)],norm,rtol=0.,atol=1.e-9)
    assert np.allclose(base.num[:len(direct)],direct,rtol=0.,atol=1.e-9)
    stats,_ = base.finish()
    for name,val in stats.items():
        assert np.isclose(val,truth[name],rtol=0.,atol=1.e-8)
    assert checks(stats)==truth.half_ok
    for method,total in zip(modes,totals):
        s = summary(total)
        assert s["episodes"]==stats["episodes"]
        assert abs(s["weight2"]-stats["weight2"])<1.e-8
        yield dict(kic=row.kic,source=row.source,receiver=row.receiver,split=split,
                   method=method,**s)


def main():
    scored()
    primary = pd.read_csv(HERE/"primary.csv").set_index(["kic","split"])
    checks_table = pd.read_csv(HERE/"decisions.csv").set_index("kic")
    injections = pd.read_csv(HERE/"injected.csv")
    shifted = pd.read_csv(HERE/"shifted.csv.gz")
    windows = pd.read_csv(HERE/"episodes.csv")
    overlap = pd.read_csv(HERE/"overlap.csv").set_index(["kic","split"])
    assert len(primary)==8 and len(injections)==40 and len(shifted)==2560
    variants = []
    for kic,row in DIRS.items():
        for split in SPLITS:
            s = primary.loc[(kic,split)]
            e = windows[(windows.kic==kic)&(windows.split==split)&(windows.geometry=="dynamical")]
            assert len(e)==s.episodes
            assert np.isclose(e.weight2.sum(),s.weight2)
            if len(e):
                assert np.allclose([e.direct.sum(),e.contrast.sum()],[s.direct,s.contrast])
            assert (~e.shares_cadence).sum()==overlap.loc[(kic,split),"gained"]
            variants.extend(compare(row,split,s))
        a,b = [primary.loc[(kic,s)] for s in SPLITS]
        decision = checks(a) and checks(b) and b["rank"]<=LIMIT
        assert checks_table.loc[kic,"passes"]==decision
        ref = injections[(injections.kic==kic)&(injections.ppm==0)]
        assert len(ref)==2 and (ref.both_pass==decision).all()
    result = pd.DataFrame(variants)
    write(result,"descriptive.csv")
    print("Verified 256 direct rotation sums and denominators, both halves, event contributions,")
    print("four decisions, baseline equivalence and zero-amplitude injection consistency.")
    print(result.query('method=="median"').round(4).to_string(index=False))


if __name__=="__main__":
    main()
