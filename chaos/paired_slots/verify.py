"""Verify the frozen screen and exact bit counts. Use --cache for a full replay."""
import itertools
from replay import (HERE, OLD, LEVELS, FAMILIES, METHODS, READERS, lock, replay, library,
                    partition, learn, error_counts, sample_keys, summarize, np, pd, sys)


def verify():
    lock()
    r = pd.read_csv(HERE/"trials.csv")
    assert set(r.target) == {"laser", *sample_keys()}
    variants = [(a,b) for a,b in itertools.product(METHODS, READERS) if (a,b) != ("fixed","blind")]
    expected = {(k,s,f,p,a,b,c) for k in set(r.target) for s in "BC"
                for f in LEVELS["laser" if k=="laser" else "TESS"] for p in FAMILIES
                for a,b in variants for c in ("nominal","calibrated")}
    fields = ["target","stage","sigma","predictor","timing","reader","case"]
    assert len(expected) == len(r) == 5280
    assert set(r[fields].itertuples(index=False,name=None)) == expected
    assert ((r.source=="laser")==(r.target=="laser")).all()
    assert (r.frames >= 64).all() and (r.depth > 0).all() and (r.depth < 1).all()
    for name in ("early","agree","false_one","missed_one"):
        assert r[name].between(0,r.frames).all()
    for name,keys in (("depth",["target","predictor","case"]), ("frames",["target","stage"]),
                      ("early",["target","stage","timing"]),
                      ("agree",["target","stage","timing","sigma"])):
        assert (r.groupby(keys)[name].nunique()==1).all()
    assert (r.agree[(r.sigma==0)|(r.timing=="fixed")] == r.frames[(r.sigma==0)|(r.timing=="fixed")]).all()
    np.testing.assert_allclose(r.ber, (r.false_one+r.missed_one)/(2*r.frames), atol=1e-10)
    pd.testing.assert_frame_equal(pd.read_csv(HERE/"summary.csv"), summarize(r), check_exact=False)
    m = r[((r.source=="laser") & (r.sigma==.01)) | ((r.source=="TESS") & (r.sigma==.05))]
    keys = ["target","stage","predictor","case"]
    x = m.merge(m[m.timing=="fixed"][keys+["ber"]], on=keys, suffixes=("","_fixed"), validate="m:1")
    x["gain"] = (x.ber<=.8*x.ber_fixed) & (x.ber_fixed>0)
    x["good"] = x.ber <= .10
    both = x.groupby(["source","target","predictor","case","timing","reader"])[["gain","good"]].all().reset_index()
    assert not both[both.case=="calibrated"].gain.any()
    y = both[(both.source=="TESS") & (both.predictor=="local") & (both.case=="nominal")]
    assert y.groupby(["timing","reader"]).good.sum().tolist() == [31,29,30,30,27]
    b = m[(m.source=="TESS") & (m.predictor=="local") & (m.case=="nominal") & (m.timing=="risk")]
    assert b[b.reader=="direct"][["frames","agree","false_one","missed_one"]].sum().tolist() == [
        48808,42087,644,7190]
    # The full reference curves and the laser remain optional.
    with np.load(OLD/"example.npz") as z:
        a = z["x"]
        key = str(z["TICID"])
    lib = library(a)
    params = learn(a,lib)
    v = partition(a,"discovery")[0]
    demo = replay(key,(lib,params,partition(a,"cal")[0],(v,v)))
    assert len(demo) == 160 and demo.frames.min() >= 64
    e = np.zeros((3,2))
    t = np.array([0,1,1])
    u = np.array([1,1,0])
    assert error_counts(e,t,u,.03,"direct") == (0,2)
    assert error_counts(e,t,u,.03,"blind") == (0,0)
    if "--cache" in sys.argv:
        whole = pd.concat([replay(k) for k in ["laser"]+sample_keys()],ignore_index=True)
        pd.testing.assert_frame_equal(r,whole,check_exact=False,atol=1.e-10,rtol=2.e-6)
    print("Paired slots verified for 32 TESS stars and the laser, two visits and 5,280 settings.")


if __name__ == "__main__":
    verify()
