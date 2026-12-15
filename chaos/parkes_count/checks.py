"""Independent fast checks of the byte sum, spin clock and rotation indexing."""
import numpy as np
from scipy.stats import spearmanr
from power import BLOCK,CH,DELAY,GPU,cpu
from fold import clock,SIZE,STEP
from timing import candidates


def unpack(gpu=False):
    rng = np.random.default_rng(152)
    raw = rng.integers(0,256,(3*BLOCK,128),dtype="u1")
    out = cpu(raw)
    p = np.unpackbits(raw,axis=1).reshape(len(raw),128,4,2)
    q = 2*p[:,:,:,0]+p[:,:,:,1]
    result = np.zeros_like(out)
    for k,j in enumerate(CH):
        d = DELAY[k]
        result[:,k%2] += q[d:d+len(out),j].sum(axis=1,dtype=np.uint16)
    np.testing.assert_array_equal(result,out)
    if gpu:
        np.testing.assert_array_equal(GPU()(raw),result)


def mock():
    rng = np.random.default_rng(253)
    m = (8*SIZE//BLOCK+2)*BLOCK
    y = rng.integers(325,360,size=(m,2),dtype=np.uint16)
    p = 253072.
    t = np.rint((np.arange(800)+.38)*p/STEP).astype(int)
    amp = rng.integers(3,60,size=len(t))
    phase = np.arange(-200,201)
    pulse = np.exp(-.5*(phase/28.)**2)
    y[t[:,None]+phase] += np.rint(amp[:,None,None]*pulse[None,:,None]).astype("u2")
    curve = clock(y,y.reshape(-1,BLOCK,2).mean(axis=1))
    row = curve.iloc[curve.strength.argmax()]
    assert abs(row.period_us-p)<2. and abs(row["bin"]/512-.38)<.01
    print("Mock period offset in microseconds",row.period_us-p)
    a = rng.normal(size=4232)
    v = np.exp(a[124:124+3900]+.1*rng.normal(size=3900))
    k,table = candidates(a,v)
    assert k==124
    at = spearmanr(a[k:k+800],v[:800]).statistic
    assert abs(at-table.rho[k])<1.e-10
    print("Mock integer start",k,"Spearman",round(at,4))


if __name__=="__main__":
    import sys
    unpack("--gpu" in sys.argv)
    mock()
