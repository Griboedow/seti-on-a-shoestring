"""Numerical cross-check of phase indexing against a slow direct calculation."""
import hashlib,gzip,json
from pathlib import Path
import numpy as np
import pandas as pd
import search, exhaustive

for entry in json.loads(Path("manifest.json").read_text()):
    assert hashlib.sha256(gzip.open(entry["file"],"rb").read()).hexdigest()==entry["sha256_uncompressed"]
rng=np.random.default_rng(42)
for length in search.LENGTHS:
    n=6
    a,b=[search.normalize(rng.normal(size=(n,length))) for _ in range(2)]
    valid=np.ones((n,n),dtype=bool)
    valid[0,1]=valid[1,0]=False
    scanner=exhaustive.Scanner(a,b,valid)
    for _ in range(5):
        g=rng.integers(length,size=n)
        score,i,j,z=scanner.max_score(g)
        brute=-2.
        for u,v in zip(*np.where(np.triu(valid,1))):
            for shift in range(length):
                arr=np.stack([a[u],np.roll(a[v],shift),np.roll(b[u],g[u]),np.roll(b[v],g[v]+shift)])
                brute=max(brute,(arr@arr.T)[np.triu_indices(4,1)].min())
        np.testing.assert_allclose(score,brute,atol=1.e-12)
assert not pd.read_csv("mast_samples.csv.gz").duplicated(["kic","tn"]).any()
h=pd.read_csv("phase_trials.csv.gz")["7"]
assert len(h)==5000 and (h.iloc[1:]>=h.iloc[0]).sum()==2936
print("Source checksums, 25 brute-force comparisons, MAST timestamps and reported tail count passed.")
