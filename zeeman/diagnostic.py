"""Measure held-out ability to recognize magnetic white dwarfs in composite spectra."""
import os
for var in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[var]='1'
from standards import ROOT,SCR,TARGET,np,pd,hashlib
from scipy.optimize import linear_sum_assignment
import time,sys
FRAC=[.03,.0726,.1,.2,1.]
SIMS=19999
SEED=1817097
RHO=.10

def save(rows,name):
    pd.DataFrame(rows).to_csv(ROOT/name,index=False,float_format='%.12g')

def read(target=False):
    a=pd.read_csv(ROOT/'standards.csv')
    sel=a[a.has_xp_continuous&((a.source==TARGET)==target)].copy()
    check=pd.read_csv(ROOT/('target_files.csv' if target else 'controls_files.csv'))
    data=[]
    for r in check.itertuples():
        assert hashlib.sha256((SCR/r.name).read_bytes()).hexdigest()==r.sha256
        data.append(pd.read_csv(SCR/r.name))
    xp=pd.concat(data).rename(columns={'source_id':'source'})
    assert sorted(xp.source)==sorted(sel.source)
    df=sel.merge(xp,validate='one_to_one').set_index('source')
    assert (df.bp_basis_function_id==56).all() and (df.rp_basis_function_id==57).all()
    x=np.hstack([np.array([np.fromstring(s[1:-1],sep=',') for s in df[v+'_coefficients']])
                 for v in ['bp','rp']])
    assert x.shape==(len(df),110) and np.isfinite(x).all()
    # Coefficients describe a common internal instrument, scaled linearly with flux.
    norm=x*10**(.4*(df.phot_g_mean_mag.to_numpy()[:,None]-15))
    return df,pd.DataFrame(norm,index=df.index)

def pair(d):
    mag=d[d['class']=='DAH']
    comp=d[d['class']=='DA']
    red=d[d['class']=='M']
    assert [len(v) for v in (mag,comp,red)]==[20,93,74]
    cost=sum(((mag[key].to_numpy()[:,None]-comp[key].to_numpy())/scale)**2
             for key,scale in [('Teff',350.),('BP-RP',.1),('phot_g_mean_mag',1.)])
    i,j=linear_sum_assignment(cost)
    a=mag.iloc[i]
    b=comp.iloc[j]
    return a,b,red,cost[i,j]

def scatter(x):
    y=x-x.mean(axis=0)
    return y.T@y/len(y)

def regularize(v):
    return v+np.eye(len(v))*(RHO*v.trace()/len(v))

def train(d,x):
    a,b,c,cost=pair(d)
    m=x.loc[a.index].to_numpy()
    n=x.loc[b.index].to_numpy()
    r=x.loc[c.index].to_numpy()
    group=np.arange(len(c))%5
    pairs=pd.DataFrame(dict(pair=np.arange(len(a)),magnetic=a.index,comparison=b.index,
          field_MG=a.B.to_numpy(),temperature=a.Teff.to_numpy(),other_K=b.Teff.to_numpy(),
          colour=a['BP-RP'].to_numpy(),other_colour=b['BP-RP'].to_numpy(),
          g=a.phot_g_mean_mag.to_numpy(),other_g=b.phot_g_mean_mag.to_numpy(),cost=cost))
    save(pairs,'pairs.csv')
    swap=np.random.default_rng(SEED).choice([-1.,1.],size=(SIMS+1,len(m)))
    swap[0]=1.
    checks=[];outputs=[];curves=[]
    for f in FRAC:
        # The total scatter about the joint mean is label-invariant. Its Fisher
        # direction has the same sign as the corresponding within-class fit.
        correct=np.zeros(len(swap))
        hit=np.zeros(len(swap))
        count=0
        for i in range(len(m)):
            keep=np.arange(len(m))!=i
            use=group!=i%5
            w=np.vstack([m[keep],n[keep]])
            centre=(1-f)*r[use].mean(axis=0)+f*w.mean(axis=0)
            cov=(1-f)**2*scatter(r[use])+f**2*scatter(w)
            weights=np.linalg.solve(regularize(cov),(f*(m[keep]-n[keep])).T)/keep.sum()
            held1=(1-f)*r[~use]+f*m[i]-centre
            held2=(1-f)*r[~use]+f*n[i]-centre
            s1=swap[:,keep]@(weights.T@held1.T)
            s2=swap[:,keep]@(weights.T@held2.T)
            which=swap[:,i]
            diff=(s1.mean(axis=1)-s2.mean(axis=1))*which
            correct+=(diff>0)
            hit+=((s1*which[:,None])>0).sum(axis=1)+((s2*which[:,None])<0).sum(axis=1)
            count+=2*len(held1)
            checks.append(dict(fraction=f,pair=i,field_MG=a.B.iloc[i],red_group=i%5,n_red=len(held1),
                     magnetic=s1[0].mean(),comparison=s2[0].mean(),right=diff[0]>0,
                     sensitivity=np.mean(s1[0]>0),specificity=np.mean(s2[0]<0)))
        acc=hit/count
        stage=pd.DataFrame([v for v in checks if v['fraction']==f])
        for tag,sub in [('all',stage),('up_to_5MG',stage[stage.field_MG<=5]),
                         ('above_5MG',stage[stage.field_MG>5])]:
            member=(sub.sensitivity+sub.specificity)/2
            curves.append(dict(fraction=f,group=tag,pairs=len(sub),right=int(sub.right.sum()),
             accuracy=np.average(member,weights=sub.n_red),sensitivity=np.average(sub.sensitivity,weights=sub.n_red),
             specificity=np.average(sub.specificity,weights=sub.n_red)))
        outputs.append(dict(fraction=f,pairs=len(m),right=int(correct[0]),individual=count,accuracy=acc[0],
                   rank_pairs=np.mean(correct>=correct[0]),rank_accuracy=np.mean(acc>=acc[0]),
                   useful=(correct[0]>=16 and acc[0]>=.75)))
    save(checks,'held_pairs.csv');save(curves,'strength.csv')
    print(pd.DataFrame(outputs).to_string(index=False),flush=True)
    save(outputs,'power.csv')

if __name__=='__main__':
    if '--watch' in sys.argv:
        while not (ROOT/'controls_files.csv').exists():time.sleep(60)
    train(*read())
