"""Check the exact bounds independently, including support and repeated commands."""
from collections import defaultdict
import numpy as np
from fusion import run,HERE


def check():
    tables = run()
    bounds = tables["bounds"]
    short = bounds[bounds.radius==0].set_index("panel")
    for p in ["fig2b","fig3b"]:
        assert min(short.loc[p,["balanced_gain","accuracy_gain"]])>.05
    assert max(short.loc["fig2h",["balanced_gain","accuracy_gain"]])<0
    assert short.min_errors.tolist()==[144,43,40,32,75]
    assert short.difference_errors.tolist()==[56,18,9,52,12]
    assert not tables["clocks"].cycle_errors.any()
    with np.load(HERE/"decisions.npz") as f:
        for r in bounds.itertuples():
            z = f[r.panel]
            groups = defaultdict(list)
            for i in range(r.radius,len(z)-r.radius):
                key = z[i-r.radius:i+r.radius+1,1:3].tobytes()
                groups[key].append(z[i,[0,3]])
            assert len(groups)==r.contexts
            assert sum(len(v) for v in groups.values())==r.n
            counts = [np.sum(v,axis=0,dtype=int) for v in groups.values()]
            errors = sum(np.minimum(c,len(v)-c) for c,v in zip(counts,groups.values(),strict=True))
            np.testing.assert_array_equal(errors,[r.min_errors,r.min_disagreements])
    print("Both primary panels beat the entire instantaneous two-bit table family.")


if __name__=="__main__":
    check()
