"""Post-selection diagnostics of correlated but small colour residuals."""
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from scipy.stats import spearmanr, rankdata
from scipy.optimize import least_squares
from fetch import load,ROOT
from search import subset,predict,features

def corr(a,b,seed=216):
    a,b=np.asarray(a),np.asarray(b)
    m=np.isfinite(a)&np.isfinite(b)
    a=a[m]
    b=b[m]
    if len(a)<5:
        return {'n':len(a)}
    rho=float(spearmanr(a,b).statistic)
    rng=np.random.default_rng(seed)
    reps=[]
    for _ in range(10):
        i=rng.integers(0,len(a),size=(200,len(a)))
        x=rankdata(a[i],axis=1)-(len(a)+1)/2
        y=rankdata(b[i],axis=1)-(len(b)+1)/2
        reps.extend(np.sum(x*y,axis=1)/(np.linalg.norm(x,axis=1)*np.linalg.norm(y,axis=1)))
    return {'n':len(a),'rho':rho,'bootstrap_95':np.quantile(reps,[.025,.975]).tolist()}

def sky_control(v):
    # Nearby in angle but at discrepant distances. Require disjoint pairs, with
    # no dependence on the measured infrared excess in the pairing rule.
    ra,dec=np.deg2rad(v.RA_ICRS.to_numpy()),np.deg2rad(v.DE_ICRS.to_numpy())
    xyz=np.column_stack((np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)))
    i,j=cKDTree(xyz).query_pairs(2*np.sin(np.deg2rad(.1)/2),output_type='ndarray').T
    theta=np.rad2deg(2*np.arcsin(np.linalg.norm(xyz[i]-xyz[j],axis=1)/2))*3600
    plx=v.Plx.to_numpy()
    mask=(theta>=20)&(np.abs(plx[i]-plx[j])>np.maximum(2.,.12*np.maximum(plx[i],plx[j])))
    picked=[]
    used=set()
    for t in np.argsort(theta):
        if mask[t] and i[t] not in used and j[t] not in used:
            used.update([i[t],j[t]])
            picked.append(t)
    a=v.iloc[i[picked]]
    b=v.iloc[j[picked]]
    out=pd.DataFrame({'id1':a.index,'id2':b.index,'sep':theta[picked]})
    for k in ['z','delta_KW3','delta_W23','delta_JK','delta_GK','dG','c']:
        out[k+'_1']=a[k].to_numpy()
        out[k+'_2']=b[k].to_numpy()
    return out

def optical_features(x,suffix=''):
    # G−J is constructed without WISE. Differencing separate medians can leave
    # a small offset, but neither a target's Ks nor W3 enters these predictors.
    a=x['dG'+suffix].to_numpy()
    b=(x['delta_GK'+suffix]-x['delta_JK'+suffix]).to_numpy()
    c=x['c'+suffix].to_numpy()-1.7
    return np.column_stack((np.ones(len(x)),a,b,c,a*c,b*c,a*c*c,b*c*c,
                            a**2,b**2,c**2,a*b))

def field_rate(q,held,k):
    """Exact mean for independently drawn field analogues, distinct within each pair."""
    tree=cKDTree(features(held))
    cases=[]
    for suffix in ['_1','_2']:
        stars=q[[k+suffix for k in ['c','Ksmag','lat','beta','vt']]].copy()
        stars.columns=stars.columns.str[:-2]
        cases.append(tree.query(features(stars),k=k)[1])
    a,b=cases
    expected={}
    for key in ['excess','tail','neg','near_tail']:
        hits=held[key].to_numpy().astype(int)
        p=[]
        for u,v in zip(a,b):
            overlap=np.intersect1d(u,v,assume_unique=True)
            p.append((hits[u].sum()*hits[v].sum()-hits[overlap].sum())/(k*k-len(overlap)))
        expected[key]={'expected_count':float(np.sum(p)),
                       'probability_any':float(1-np.prod(1-np.asarray(p)))}
    return expected

def run():
    q=pd.read_csv(ROOT/'pair_scores.csv')
    q=q[q.in_primary].copy()
    _,_,train,valid,_=subset(load('stars'),load('systems'))
    held=predict(valid,train)
    X=optical_features(held)
    ok=np.isfinite(X).all(axis=1)&(held.e_Jmag<.05)&(held.z.abs()<=5)
    y=held.z.to_numpy()[ok]
    coeff=least_squares(lambda beta:X[ok]@beta-y,np.zeros(X.shape[1]),loss='soft_l1').x
    for i in ['_1','_2']:
        q['adjusted'+i]=q['z'+i]-optical_features(q,i)@coeff
    # Bidirectional prediction between two halves of the independent field pool.
    f=pd.concat([train,valid]).sort_index()
    m=np.random.default_rng(4334).random(len(f))<.5
    pieces=[]
    for side in [m,~m]:
        for chunk in np.array_split(np.flatnonzero(side),5):
            pieces.append(predict(f.iloc[chunk],f.loc[~side]))
    field=pd.concat(pieces).sort_index()
    sky=sky_control(field)
    sky.to_csv(ROOT/'sky_controls.csv',index=False,float_format='%.7g')
    out={}
    has_w2=q.delta_W23_1.notna()&q.delta_W23_2.notna()
    for name,p in [('physical',q),('twins',q[q.twin]),('twins_with_w2',q[q.twin&has_w2]),
                   ('separation_above_50',q[q.Sep>=50]),
                   ('no_positive_or_negative_tail',q[(q.z_1.abs()<1.645)&(q.z_2.abs()<1.645)]),
                   ('matched_sky_only',sky),('sky_within_120',sky[sky.sep<=120])]:
        out[name]={}
        for k in ['z','delta_KW3','delta_W23','delta_JK','delta_GK','dG','adjusted']:
            if k+'_1' in p:
                out[name][k]=corr(p[k+'_1'],p[k+'_2'])
    out['independent_field_pairs']={name:{str(k):field_rate(p,held,k) for k in [64,125,250]}
                                    for name,p in [('all',q),('twins',q[q.twin])]}
    (ROOT/'correlation_controls.json').write_text(json.dumps(out,indent=2)+'\n')
    print(json.dumps(out,indent=2))

if __name__=='__main__':
    run()
