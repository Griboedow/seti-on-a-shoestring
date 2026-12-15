"""All 128 messages through the observed cross-site ranking errors."""
from functools import lru_cache

import numpy as np
import pandas as pd

from ordering import CODES, POW, RULES, SECTIONS, blocks, source, save

L,R = np.triu_indices(8,1)
ID = np.arange(128)
BITERR = np.array([i.bit_count() for i in ID])[ID[:,None]^ID[None,:]]


def signatures(x):
    return np.sign(x[:,L]-x[:,R]).astype(np.int16)


def patterns(x,create=False):
    # Store aggregate multiplicities of rank error patterns, no amplitude traces.
    rows = []
    for j in (1,2):
        b = blocks(x,j,0)
        for i,who in enumerate(("parkes","fast")):
            ix = np.argsort(b[:,:,i],axis=1,kind="stable")
            dest = np.take_along_axis(b[:,:,1-i],ix,axis=1)
            ranks = (dest[:,None,:]<dest[:,:,None]).sum(axis=2)
            uniq,n = np.unique(ranks,axis=0,return_counts=True)
            for v,w in zip(uniq,n):
                rows.append(dict(section=SECTIONS[j],sorted_at=who,count=w,
                                 **{f"r{k}":int(z) for k,z in enumerate(v)}))
    return save("patterns",pd.DataFrame(rows),create)


@lru_cache(maxsize=None)
def solve(pattern,rule):
    code = CODES[rule]
    recv = np.array(pattern)[code]
    pivot = ((recv[:,:7]>recv[:,7:8])*POW).sum(axis=1)
    # Maximizing concordance minus discordance ignores tied measurements.
    score = signatures(recv) @ signatures(code).T
    best = score==score.max(axis=1,keepdims=True)
    total = best.sum(axis=1)
    return np.array([(pivot==ID).mean(), BITERR[ID,pivot].mean()/7,
                     (best.diagonal()/total).mean(), ((BITERR*best).sum(axis=1)/total).mean()/7,
                     (total>1).mean()])


def channel(df,create=False):
    rows = []
    for (sec,by),q in df.groupby(["section","sorted_at"],sort=False):
        for rule in RULES:
            ideal = solve(tuple(range(8)),rule)
            np.testing.assert_array_equal(ideal,[1,0,1,0,0])
            rates = np.average([solve(tuple(r[3:]),rule) for r in q.itertuples(index=False,name=None)],
                               weights=q["count"],axis=0)
            rows.append(dict(section=sec,sorted_at=by,code=rule,blocks=int(q["count"].sum()),
                             pivot_word=rates[0],pivot_ber=rates[1],nearest_word=rates[2],
                             nearest_ber=rates[3],multiple=rates[4]))
    return save("channel",pd.DataFrame(rows),create)


if __name__=="__main__":
    print(channel(patterns(source(),True),True).to_string(index=False))
