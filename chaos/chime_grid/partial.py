"""Keep both primary events intact. Recover matched duration on event 2 separately."""
import sys
import numpy as np
from audit import pin
import reduction

strict = reduction.common


def support(dataset, indices, shifts, trim):
    try:
        return strict(dataset,indices,shifts,trim)
    except ValueError as exc:
        if str(exc) != "Insufficient common interval [-18600,-59221), 590 channels":
            raise
    channels = np.flatnonzero(indices)
    lower = []
    upper = []
    for pos in range(0,len(dataset),reduction.BATCH):
        span = slice(pos,pos+reduction.BATCH)
        mask = np.isfinite(dataset[span]).all(axis=1)
        for j in np.flatnonzero(indices[span]):
            r = mask[j]
            i = pos+j
            a,b = r.argmax(),len(r)-r[::-1].argmax()
            assert r.any() and r[a:b].all()
            lower.append(int(a+shifts[i]+trim))
            upper.append(int(b+shifts[i]-trim))
    a,b = np.array(lower),np.array(upper)
    length = 35537
    # A largest intersection of intervals has a leftmost optimum at a start.
    starts = np.unique(a)
    counts = ((a[:,None]<=starts)&(b[:,None]>=starts+length)).sum(axis=0)
    lo = int(starts[np.argmax(counts)])
    mask = (a<=lo)&(b>=lo+length)
    assert (lo,lo+length,int(mask.sum())) == (-56689,-21152,532)
    assert (counts==counts.max()).sum()==1
    return channels[mask],lo,lo+length,dict(empty=0,interrupted=0,
        omitted=58,strict_interval=[max(lower),min(upper)],secondary=True)


def run(create=False):
    for name in ("plan","reducer","partial_plan"):
        pin(name)
    reduction.common = support
    try:
        reduction.run(create)
    finally:
        reduction.common = strict


if __name__ == "__main__":
    run("--create" in sys.argv)
