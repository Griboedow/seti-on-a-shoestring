"""Confirm support, exact local fits and the independent slope convention."""
from filters import np,median,line,shoulders,centers,normalize


def check():
    rng = np.random.default_rng(20261215)
    tested,slopes = 0,0
    for n in [19,49,221,1000]:
        i = np.arange(n)
        y = 123456.+.7*i+rng.normal(0,5,n)
        good = rng.random(n)>.16
        good[n//2:n//2+12] = False
        very = good.copy()
        very[::5] = False
        for g in [good,very]:
            m = median(y,g)
            fit = line(y,g)
            r = shoulders(y,g)
            pos = centers(g)
            for k in i:
                select = g&(abs(i-k)<=24)
                if select.sum()>=7:
                    u = i[select]-k
                    level = np.linalg.lstsq(np.c_[np.ones(len(u)),u],y[select],rcond=None)[0][0]
                    assert abs(fit[k]-level)<1.e-8
                    assert abs(m[k]-np.median(y[select]))<1.e-10
                    assert pos[k]==np.median(i[select])
                    tested += 1
                else:
                    assert np.isnan(fit[k]) and np.isnan(m[k]) and np.isnan(pos[k])
                lo = g&(i>=k-48)&(i<=k-25)
                hi = g&(i>=k+25)&(i<=k+48)
                if min(lo.sum(),hi.sum())>=7:
                    v = ((np.median(y[hi])-np.median(y[lo]))/
                         (np.median(i[hi])-np.median(i[lo])))
                    assert abs(v-r[k])<1.e-10
                    slopes += 1
                else:
                    assert np.isnan(r[k])
            # Varying masked input values cannot affect either fit or slope.
            z = y.copy()
            z[~g] = 9.e9
            for fn in [median,line,shoulders]:
                np.testing.assert_allclose(fn(y,g),fn(z,g),equal_nan=True)
            assert np.isnan(normalize(np.zeros(n),g)[1])
    print('Local fits checked',tested,'independent slopes checked',slopes)


if __name__=='__main__':
    check()
