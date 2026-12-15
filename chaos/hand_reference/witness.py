"""Keep boundary times and one small raw cross-check of the two filter fits."""
import sys
import numpy as np
from responses import HERE, SECTIONS, DATES, layout, plan, pin


def record(section,create=False):
    import gather
    plan()
    arrays = {}
    for day in DATES:
        t,x = gather.inputs(day,section)
        arrays["t"+str(day)] = t
        _,frames = layout(day,section,t)
        j,tr,va = frames[0]
        if day==DATES[0]:
            # First eligible group, first band, three consecutive scored events.
            ids = np.r_[tr,va[:3]]
            arrays.update(signals=x[ids,:,:1],index=ids+SECTIONS[section][0])
        del x
    path = HERE/(section+"_sample.npz")
    if create and not path.exists():
        np.savez_compressed(path,**arrays)
    with np.load(path) as old:
        assert set(old.files)==set(arrays)
        for k,v in arrays.items():
            np.testing.assert_array_equal(old[k],v)


def receipt(section,create=False):
    files = ["model_lock.json","witness.py","acquire_lock.json","ranges.csv"]
    if section=="confirmation":
        files.append("development_lock.json")
    files.extend(section+s for s in [".npz","_sample.npz","_layout.csv","_accuracy.csv",
                                     "_outcomes.csv","_bound.csv","_trials.csv"])
    pin(section+"_lock",files,create)


if __name__=="__main__":
    for part in SECTIONS:
        if "--"+part in sys.argv:
            record(part,True)
            receipt(part,True)
