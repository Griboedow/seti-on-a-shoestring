"""Compare accelerated search and null to exhaustive toy calculations."""
from screen import *
def check():
    rng=np.random.default_rng(42)
    n=355
    d=pd.DataFrame(dict(source_id=np.arange(n),y=rng.uniform(-400,750,n),
         face=rng.integers(0,12,n),w1=rng.normal(0,.15,n),w2=rng.normal(0,.15,n),
         ratio=rng.normal(0,.1,n),sep=rng.uniform(.39,.5,n),mad_rv=rng.uniform(0,14,n),
         v=rng.normal(0,140,n),s=rng.uniform(1,8,n)))
    edges=eligible(d)
    f=d.face.to_numpy()
    a=list(d.itertuples())
    expected=[(i,j) for i,x in enumerate(a) for j,y in enumerate(a)
      if x.face!=y.face and 20<=y.y-x.y<=640 and abs(x.sep-y.sep)<=.025 and
      max(abs(x.w1-y.w1),abs(x.w2-y.w2),abs(x.ratio-y.ratio))<=np.log(1.3)]
    assert sorted(zip(edges[0],edges[1]))==expected
    groups=blocks(d)
    for k in range(10):
        v=scramble(d.v.to_numpy(),groups,rng)
        assert np.array_equal(np.sort(v),np.sort(d.v.to_numpy()))
        direct=[(i,j) for i,j in expected if abs((a[j].y+v[j])-(a[i].y+v[i]))<=np.hypot(a[i].s,a[j].s)]
        hits=[set() for _ in range(n)]
        for i,j in direct:hits[i].add(f[j]);hits[j].add(f[i])
        assert (len(direct),max(map(len,hits)))==result(edges,v,f)
    print(n,len(expected),'pairs and ten complete random assignments verified')
if __name__=='__main__':check()
