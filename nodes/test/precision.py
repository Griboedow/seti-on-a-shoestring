"""Audit the later weights against a still tighter integration at every cadence."""
import numpy as np
import pandas as pd
from orbit import HERE,DIRS,Trajectory,survey,terms,load,weights,write
from timing import scored


def main():
    scored()
    rows = []
    for kic,row in DIRS.items():
        # This is a convergence check only. No weights in the test are replaced.
        s = Trajectory(kic,True,rtol=3.e-13)
        ref,trial = survey.Total(),survey.Total()
        for q in load(kic,"late"):
            w = weights(q)
            test = s.profile(q.t)
            flux,_ = survey.residual(q)
            c = terms(q,row,flux)
            ref.add(q,w,c)
            trial.add(q,test,c)
            rows.append(dict(kic=kic,source=row.source,receiver=row.receiver,quarter=q.number,
                 n=len(w),different=int(np.sum(w!=test)),different_usable=int(np.sum((w!=test)&np.isfinite(c[0]))),
                 max_abs_change=np.max(abs(test-w)),contrast_change=trial.pieces[-1]["contrast"]-ref.pieces[-1]["contrast"]))
        print(row.source,"late",ref.finish()[0]["score"],trial.finish()[0]["score"],flush=True)
    write(pd.DataFrame(rows),"precision.csv")


if __name__=="__main__":
    main()
