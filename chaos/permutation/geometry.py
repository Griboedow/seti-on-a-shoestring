"""Post hoc ordering distances and the cost of one adjacent-rank reversal."""
import numpy as np
import pandas as pd

from channel import CODES,signatures,solve,L,R
from ordering import save


def geometry(create=False):
    distances,swaps = [],[]
    for name,c in CODES.items():
        s = signatures(c)
        d = (28-s@s.T)//2
        # Independently count pair reversals by direct comparison for every word pair.
        direct = np.count_nonzero((c[:,L]<c[:,R])[:,None,:]!=(c[:,L]<c[:,R])[None,:,:],axis=2)
        np.testing.assert_array_equal(d,direct)
        assert np.all(np.diag(d)==0)
        pairs = d[np.triu_indices(128,1)]
        assert pairs.min()>0 and pairs.size==8128
        nearest = np.sort(d,axis=1)[:,1]
        for j in range(1,29):
            distances.append(dict(code=name,distance=j,pairs=int((pairs==j).sum()),
                                  nearest_words=int((nearest==j).sum())))
        for j in range(7):
            p = list(range(8))
            p[j],p[j+1] = p[j+1],p[j]
            a,b,u,v,t = solve(tuple(p),name)
            swaps.append(dict(code=name,lower_rank=j+1,upper_rank=j+2,
                              pivot_word=a,pivot_ber=b,nearest_word=u,nearest_ber=v,multiple=t))
    return (save("distances",pd.DataFrame(distances),create),
            save("reversals",pd.DataFrame(swaps),create))


if __name__=="__main__":
    d,w = geometry(True)
    print(d[d.distance<=3].to_string(index=False))
    print(w.groupby("code").mean().to_string())
