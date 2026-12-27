"""Group-centred comparisons at the two fixed WISE frequencies."""
from timing import ROOT, W, C, TRIALS, save, np, pd


def design(t):
    x = 2*np.pi*(t-C.epoch)/C.period
    fo,fa = TRIALS.frequency
    po,pa = TRIALS.peak_rad
    o = 2*np.pi*fo*(t-W.bjd[0])-po
    a = 2*np.pi*fa*(t-W.bjd[0])-pa
    return np.column_stack([np.cos(v) for v in (o,a,2*x,2*a)] +
                           [np.sin(v) for v in (o,a,2*x,2*a)])


def prepare(data,band,variant):
    d = data.groupby("group").filter(lambda g:len(g)>=2)
    if variant=="drop":
        d=d[d.group!=d.groupby("group").size().idxmax()]
    groups,j,n=np.unique(d.group,return_inverse=True,return_counts=True)
    assert len(groups)>=12
    z=np.c_[design(d["t_"+band].to_numpy()), d[band].to_numpy()]
    for k in range(len(groups)):
        z[j==k] -= z[j==k].mean(axis=0)
    w=1/np.sqrt(n[j]) if variant!="transit" else np.ones(len(d))
    return groups,j,z[:,:-1],z[:,-1],w


def matrix(x,j,w):
    """Map all measured log-flux contrasts to full and deleted group estimates."""
    blocks=[]
    for k in range(-1,j.max()+1):
        a=w*(j!=k)
        A=x*a[:,None]
        assert np.linalg.matrix_rank(A)==x.shape[1]
        blocks.append(np.linalg.pinv(A)*a[None,:])
    return np.stack(blocks)


def error(b):
    n=len(b)-1
    return b[1:].std(axis=0)*np.sqrt(n-1)


def predict(x,y,ops,j,w):
    b=ops@y
    pred=(x*b[1:][j]).sum(1)
    mse=np.average((y-pred)**2,weights=w**2)
    return b,mse


def gate(b):
    c=b[:,0]
    diff=c-b[:,1]
    return (c[0]>2*error(c))&(diff[0]>2*error(diff))&(c[1:].min(axis=0)>0)&(diff[1:].min(axis=0)>0)


def inject(x,y,j,ops):
    rng=np.random.default_rng(1817)
    signs=rng.choice([-1,1],(j.max()+1,4096))
    result=[]
    for orbit,alias in [(0,0),(.006,0),(.012,0),(0,.006)]:
        sim=y[:,None]*signs[j]+(x[:,0]*orbit+x[:,1]*alias-.005*x[:,2])[:,None]
        b=ops@sim
        result.append(dict(orbit=orbit,seasonal=alias,n=sim.shape[1],
                           selected=gate(b).sum(),median_orbit=np.median(b[0,0]),
                           median_seasonal=np.median(b[0,1])))
    return result


JOINT=[0,1,2,4,5,6]
ORBIT=[0,4,2,6]
SEASON=[1,5,3,7]


def analyze(source,data,band,variant):
    groups,j,x,y,w=prepare(data,band,variant)
    joint=matrix(x[:,JOINT],j,w)
    b=joint@y
    def model(keys):
        return predict(x[:,keys],y,matrix(x[:,keys],j,w),j,w)
    double,em=model(ORBIT)
    _,ea=model(SEASON)
    _,ef=model(ORBIT[:2])
    diff=b[:,0]-b[:,1]
    key=dict(source=source,band=band,weight=variant)
    main=dict(**key,groups=len(groups),n=len(y),condition=np.linalg.cond(x[:,JOINT]*w[:,None]),
              orbit=b[0,0],orbit_se=error(b[:,0]),seasonal=b[0,1],seasonal_se=error(b[:,1]),
              difference=diff[0],difference_se=error(diff),min_orbit=min(b[1:,0]),
              min_difference=min(diff[1:]),selected=gate(b),
              cos2=double[0,2],cos2_se=error(double[:,2]),sin2=double[0,3],
              max_cos2=max(double[1:,2]),mse_orbit=em,mse_seasonal=ea,mse_first=ef,
              double_pass=em<min(ea,ef) and max(double[:,2])<0)
    deletes=[dict(**key,omit=g,orbit=a[0],seasonal=a[1],cos2=f[2])
             for g,a,f in zip(groups,b[1:],double[1:])]
    if source=="photometry" and band=="g" and variant=="group":
        save(inject(x,y,j,joint),"injections")
    return main,deletes


if __name__=="__main__":
    d=pd.read_csv(ROOT/"epochs.csv")
    results,delete=[],[]
    for name,data in d.groupby("source",sort=False):
        for band in ["g","bp","rp"]:
            for mode in ["group","transit","drop"]:
                row,part=analyze(name,data,band,mode)
                results.append(row)
                delete.extend(part)
    save(results,"results")
    save(delete,"deletions")
