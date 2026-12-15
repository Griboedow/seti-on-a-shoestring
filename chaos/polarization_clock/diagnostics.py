"""Post-fit coverage diagnostics. The locked duration is never replaced."""
import numpy as np
from voltage import FILES,HERE,table
from receiver import vec,weights,fit,score

def rows():
    out=[]
    for key in FILES:
        with np.load(HERE/f'{key}.npz') as f:
            a,b=f['on']
        w=weights(a)
        # One-frame signs from a data-dependent axis on A, with no symbol constraint.
        axes=np.linalg.svd(w[:,None]*vec(a),full_matrices=False)[2]
        signs=np.where(vec(a)@axes[0]>=0,1,-1)
        fits,_=fit(a)
        for width in [1,*fits]:
            if width==1:
                labels=signs
                h=w*w
            else:
                item=fits[width]
                labels=np.repeat(item['labels'],item['lengths'])
                h=np.add.reduceat(w**2,np.r_[0,np.cumsum(item['lengths'])[:-1]])
            out.append(dict(pulse=key,frames=width,effective=float(1/(h@h)),
                            min_weight=float(min((w[labels>0]**2).sum(),(w[labels<0]**2).sum())),
                            Z_A=float(score(a,w,labels)),Z_B=float(score(b,w,labels))))
    return out

if __name__=='__main__':
    table('diagnostics.csv',rows())
