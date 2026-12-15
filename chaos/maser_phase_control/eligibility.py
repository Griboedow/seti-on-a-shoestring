"""Post-replay diagnostic. Would the original long-time coherence cut allow entry?"""
import numpy as np
from capture import HERE, STAGES, data, write
from replay import REPS, background, modify


def audit():
    src,yy,_ = background()
    xx = {s:data(s,'W3')['power'][0,0] for s in STAGES}
    output = []
    for arm in ('map','half','eighty','fast','fast_map'):
        for j in range(REPS):
            row = dict(arm=arm,trial=j)
            for s in STAGES:
                (w3,guard,_),_ = modify(j,arm,s,src[s],yy[s])
                # The nuisance is applied to Y only. Its amplitude is constant
                # across frequency within a four-transform group.
                g = np.linalg.norm(guard,axis=1)/np.linalg.norm(src[s][1],axis=1)
                power_y = np.mean(yy[s]*g[:,None]**2,axis=0)
                c = w3.mean(axis=0)
                rho = abs(c)/np.sqrt(xx[s]*power_y)
                row[s] = float(rho.min())
            row['eligible'] = int(min(row[s] for s in STAGES)>=.30)
            output.append(row)
    return output


if __name__=='__main__':
    rows = audit()
    write('eligibility.csv',rows)
    for arm in dict.fromkeys(r['arm'] for r in rows):
        sub = [r for r in rows if r['arm']==arm]
        print(arm,sum(r['eligible'] for r in sub),len(sub))
