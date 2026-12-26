"""Exact conditional relabeling probabilities by star."""
from itertools import permutations

import numpy as np
import pandas as pd


def evaluate(data):
    selected=data[(data.scale_ratio>=1.01)&(data.events>0)]
    samples=np.array([0.])
    score=0.
    stars=[]
    for name,g in selected.groupby("name"):
        axes=g[["axis_col","axis_row"]].values
        vectors=g[["col","row"]].values
        angles=axes@(vectors/np.linalg.norm(vectors,axis=1)[:,None]).T
        labels=np.array(list(permutations(range(len(g)))))
        test=angles[np.arange(len(g))[None,:],labels].sum(axis=1)
        np.testing.assert_allclose(np.diag(angles),np.cos(np.radians(g.angle)),atol=5e-9)
        score+=test[0]
        samples=(samples[:,None]+test[None,:]).ravel()
        stars.append(len(g))
    hits=(abs(selected.angle)<=30).sum()
    return dict(case=data.case.iloc[0],visits=len(selected),n_stars=len(stars),
                min_visits=min(stars),events=selected.events.sum(),within30=hits,
                cos_sum=score,permutations=len(samples),tail=(samples>=score-1e-10).sum(),
                p=np.mean(samples>=score-1e-10),median_offset=selected.length.median())


if __name__=="__main__":
    data=pd.read_csv("visits.csv")
    result=pd.DataFrame([evaluate(group) for _,group in data.groupby("case",sort=False)])
    print(result.to_string(index=False))
    result.to_csv("scores.csv",index=False,float_format="%.11g")
    main=data.query("case=='main' and scale_ratio>=1.01 and events>0")
    print(main[["name","sector","events","angle","length","weight_max","null_hits","injected_hits","noise95"]])
    print(main[["null_hits","injected_hits","trials"]].sum())
