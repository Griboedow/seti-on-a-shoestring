"""Compare both measurements and their difference on identical exposures."""
import numpy as np
import pandas as pd
import measure as m

def joint_projection(t,h,good,X,data,outputs,key,root):
    keep = np.isfinite(outputs[key]+outputs['direct'])
    idx = np.flatnonzero(keep)
    Q = m.orth(X[keep[good]])
    S = np.column_stack([data['direct'][idx],data[key][idx]])
    z = -(S-Q@(Q.T@S))
    M = np.zeros((len(t),2+Q.shape[1]))
    M[idx,:2] = z
    M[idx,2:] = Q
    b = m.shifts(M,h)
    power = m.shifts(keep[:,None].astype(float),h*h).ravel()
    ok = power>=power[0]*0.5
    norm = np.sqrt(np.maximum(0,power-(b[:,2:]**2).sum(axis=1)))
    ok &= norm>0
    zt = b[:,:2]/norm[:,None]
    result = []
    for name,u in [('direct',zt[:,0]),('inferred',zt[:,1]),('direct_minus_inferred',zt[:,0]-zt[:,1])]:
        result.append(dict(series=name,n=len(idx),scale=u[0]/norm[0],scatter=m.mad(u[ok])/norm[0],
                           rank=(u[ok]>=u[0]).mean(),lower=(u[ok]<=u[0]).mean()))
    table = pd.DataFrame(result)
    table.to_csv(root/'common.csv',index=False,float_format='%.10g')
    q = pd.DataFrame(dict(shift=np.arange(len(t)),eligible=ok,direct=zt[:,0]/norm[0],inferred=zt[:,1]/norm[0]))
    q.to_csv(root/'paired.csv',index=False,float_format='%.10g')
    s = np.full((len(t),2),np.nan)
    s[idx] = z
    np.savez_compressed(root/'scratch'/'common.npz',idx=idx,Q=Q,deficit=s,norm=norm,ok=ok,template=h)
    return table
