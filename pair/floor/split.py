"""Cross-predict means and orbital projections on separate scan halves."""
import numpy as np
import pandas as pd
from compare import HERE, prep


def measure(MA, MB, XA, XB, parity):
    # Work in rows of (star, trial) and project separate season constants.
    pieces = []
    for p in (0,1):
        a = np.stack([MA,MB,XB,XA])[:,:,parity==p].copy()
        a -= a.mean(axis=2,keepdims=True)
        pieces.append(a)
    def corr(a):
        return (a[:2]*a[2:]).sum(axis=2)/np.sqrt(
            (a[:2]**2).sum(axis=2)*(a[2:]**2).sum(axis=2))
    joint = np.concatenate(pieces,axis=2)
    r = corr(joint)
    # Adjust both sums of squares and the product after deleting one visit.
    xx = (joint**2).sum(axis=2,keepdims=True)
    xy = (joint[:2]*joint[2:]).sum(axis=2,keepdims=True)
    omissions = []
    for part in pieces:
        scale = part.shape[-1]/(part.shape[-1]-1)
        ss = xx-scale*part**2
        cross = xy-scale*part[:2]*part[2:]
        omissions.append((cross/np.sqrt(ss[:2]*ss[2:])).mean(axis=0))
    return dict(ab=r[0],ba=r[1],average=r.mean(axis=0),even=corr(pieces[0]).mean(axis=0),
                odd=corr(pieces[1]).mean(axis=0),min_delete=np.hstack(omissions).min(axis=1))


def calculate(df, corrected):
    rows = []
    rng = np.random.default_rng(1817)
    for star,g in df.groupby('star'):
        start = rng.uniform(0,2*np.pi)
        if len(g)<12 or g.parity.nunique()<2 or g.parity.value_counts().min()<4:
            continue
        cases = [('none',0.,0,0,0,0)]
        if corrected and star!=0:
            for label,signs in [('paired',(1,1,1,1)),('mean',(1,1,0,0)),('cosine',(0,0,1,1)),
                                ('opposed',(-1,-1,1,1)),('A_only',(1,0,1,0))]:
                cases.extend((label,a,*signs) for a in [.005,.01,.02])
        scale = g.scale.to_numpy() if corrected else np.ones(len(g))
        wave = np.median(g.M/scale)*np.cos(2*np.pi*(g.mjd.to_numpy()-56735)/(365.25*2.7)+start)
        data = np.array([c[1:] for c in cases])
        delta = (data[:,1:]*data[:,0,None]).T[:,:,None]*wave[None,None,:]
        X = g[['MA','MB','CA','CB','SA','SB']].to_numpy().T/scale
        values = np.broadcast_to(X[:,None,:],(6,len(cases),len(g))).copy()
        values[:4] += delta
        out = pd.DataFrame(dict(star=star,n=len(g),case=[c[0] for c in cases],added=data[:,0]))
        for term,k in [('C',2),('S',4)]:
            result = measure(*values[:2],*values[k:k+2],g.parity.to_numpy())
            for key,vals in result.items():
                out[term+'_'+key] = vals
        rows.append(out)
    trials = pd.concat(rows,ignore_index=True)
    ref = trials[(trials.star!=0)&(trials.case=='none')].set_index('star')
    trials['peers'] = len(ref)-(trials.star!=0).astype(int)
    for k in ('C_average','S_average'):
        f = ref[k]
        threshold = trials[k].to_numpy()
        lower = np.searchsorted(np.sort(f), threshold, side='left')
        lower -= (trials.star.map(f).to_numpy()<threshold).astype(int)
        trials[k+'_below'] = lower
    trials['passes'] = ((trials.C_ab>0)&(trials.C_ba>0)&(trials.C_even>0)&(trials.C_odd>0)&
                        (trials.C_min_delete>0)&(trials.C_average_below>=.99*trials.peers)&
                        (trials.S_average_below<.99*trials.peers)&(trials.peers>=100))
    return trials


def main():
    data = prep().merge(pd.read_csv(HERE/'halves.csv.gz'),on=['star','visit'],validate='one_to_one')
    data[data.star==0].to_csv(HERE/'target_split.csv',float_format='%.12g',index=False)
    for corrected,key in [(False,'raw'),(True,'corrected')]:
        u = calculate(data,corrected)
        z = u[u.case=='none'].drop(columns=['case','added'])
        z.to_csv(HERE/('split_'+key+'.csv'),float_format='%.10g',index=False)
        print(key,z.iloc[0].to_dict())
        if corrected:
            r = u[u.star!=0].groupby(['case','added']).agg(stars=('star','size'), passes=('passes','sum'))
            r.to_csv(HERE/'split_recovery.csv')
            print(r)


if __name__=='__main__':
    main()
