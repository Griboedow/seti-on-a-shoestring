"""Diagnostic direct-only and leave-one-quarter-out contrasts on the fixed support."""
import numpy as np
import pandas as pd
from orbit import DIRS,SPLITS,load,survey,weights,terms,write
from timing import scored


def evaluate(num,norm):
    score = np.divide(num,np.sqrt(norm),out=np.zeros_like(num),where=norm>1.e-7)
    return score[0],(1+np.sum(score[1:]>=score[0]-1.e-10))/len(score)


def main():
    scored()
    rows = []
    for kic,row in DIRS.items():
        for split in SPLITS:
            entries = []
            for q in load(kic,split):
                w = weights(q)
                f,scale = survey.residual(q)
                c = terms(q,row,f)
                rot = survey.offsets(q)
                num,norm,parts,_ = survey.matched(w,c,rot)
                d = c.copy()
                d[1:] *= 0.
                direct,n2,_,_ = survey.matched(w,d,rot)
                assert np.allclose(n2,norm)
                assert abs(direct[0]-parts[0])<1.e-8
                ppm_scale = scale/np.nanmedian(q.fields["PDCSAP_FLUX"][q.good])*1.e6
                entries.append((q.number,num,direct,norm,direct*ppm_scale))
            for omit in [-1]+[i[0] for i in entries]:
                num,direct,norm,weighted = np.sum([a[1:] for a in entries if a[0]!=omit],axis=0)
                score,rank = evaluate(num,norm)
                dscore,drank = evaluate(direct,norm)
                trials = np.divide(weighted,norm,out=np.zeros_like(num),where=norm>1.e-7)
                lo,hi = np.quantile(trials[1:],[.025,.975])
                rows.append(dict(kic=kic,source=row.source,receiver=row.receiver,split=split,
                     omitted_quarter=omit,weight2=norm[0],score=score,rank_descriptive=rank,
                     direct_score=dscore,direct_rank=drank,direct_fit_ppm=trials[0],
                     direct_null025_ppm=lo,direct_null975_ppm=hi))
    a = pd.DataFrame(rows)
    write(a,"direct.csv")
    print(a.query('omitted_quarter==-1 or (kic==10130039 and split=="late")').round(3).to_string(index=False))


if __name__=="__main__":
    main()
