"""Intersect two projected JPL trajectories without using a brightness measurement."""
import os
for key in ('OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','OMP_NUM_THREADS'):os.environ[key]='1'
from pathlib import Path
import sys,time,json
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'footprints'))
from predict import orbit,project,dot,sky,C,YEAR,np,pd
D=1440.
RAD=np.pi/180.
HOUR=1./24.
EPS=RAD/3600.
MARGIN=3*HOUR

def length(x):return np.sqrt(dot(x,x))
def det(a,b,n):return dot(np.cross(a,b),n)

def pairs():
    schedule=pd.read_csv(ROOT/'intervals.csv')
    targets=pd.read_csv(SCR/'targets.csv.gz')
    remove=set(pd.read_csv(ROOT.parent/'footprints/predictions.csv').tic)
    print('All mutually scheduled stars',targets.tic.nunique(),flush=True)
    bysec={}
    for s,g in targets[targets.Tmag.between(6,13)&~targets.tic.isin(remove)].groupby('sector'):
        assert g.tic.is_unique
        bysec[s]=g.drop(columns='sector').set_index('tic')
    for a in schedule[schedule.sector<=69].itertuples():
        for b in schedule[schedule.sector>69].itertuples():
            year=round((b.start+b.end-a.start-a.end)/2./YEAR)
            if year<1:continue
            u,v=a.start+MARGIN,a.end-MARGIN
            x,y=b.start+MARGIN,b.end-MARGIN
            lo=max(u,x-year*YEAR-2.)
            hi=min(v,y-year*YEAR+2.)
            if x>=y or lo>=hi:continue
            f=bysec[a.sector].join(bysec[b.sector],how='inner',lsuffix='1',rsuffix='2')
            use=(f.Camera1!=f.Camera2)|(f.CCD1!=f.CCD2)
            f=f[use].reset_index()
            if not len(f):continue
            n=sky(f.RA1,f.Dec1)
            m=sky(f.RA2,f.Dec2)
            pole=np.array([0.,-np.sin(23.43928*RAD),np.cos(23.43928*RAD)])
            n0=(n+m)/length(n+m)[:,None]
            ok=(length(n-m)<=2*EPS)&(abs(n0@pole)>=np.sin(25*RAD))
            if not ok.any():continue
            f=f[ok].copy()
            f['sector1'],f['sector2']=a.sector,b.sector
            yield f,n0[ok],year,lo,hi,x,y

def signs(o,n,grid,lag):
    """Follow the closest point on the second arc and look for changes of side."""
    a=o(grid)[None,:,:]
    vec=n[:,None,:]
    u=grid[None,:]+lag
    for _ in range(3):
        v=project(o(u,1),vec)
        delta=project(o(u)-a,vec)
        denom=dot(v,v)+dot(delta,o(u,2))
        u=u-np.clip(dot(delta,v)/denom,-2.5,2.5)
    z=det(o(u)-a,o(u,1),vec)
    return z,u

def cross(o,n,grid,lag):
    z,u=signs(o,n,grid,lag)
    i,j=np.where(np.signbit(z[:,:-1])!=np.signbit(z[:,1:]))
    if not len(i):return
    f=z[i,j]/(z[i,j]-z[i,j+1])
    t=grid[j]+f*(grid[j+1]-grid[j])
    s=u[i,j]+f*(u[i,j+1]-u[i,j])
    m=n[i]
    for _ in range(9):
        delta=o(s)-o(t)
        v,w=o(t,1),o(s,1)
        den=det(v,w,m)
        dt=det(delta,w,m)/den
        ds=det(delta,v,m)/den
        t+=np.clip(dt,-.25,.25)
        s+=np.clip(ds,-.25,.25)
    return i,t,s

def evaluate(o,d,n,t,s,year):
    a,b=o(t),o(s)
    v,w=o(t,1),o(s,1)
    p,q=project(v,n),project(w,n)
    g,h=length(p),length(q)
    angle=np.arctan2(abs(det(p,q,n)),dot(p,q))
    residual=length(project(b-a,n))
    precision=abs(dot(b-a,n))*EPS*D/(np.minimum(g,h)*np.sin(angle))
    drift=(s-t-year*YEAR)*24.
    keep=(abs(drift)>=2.)&(abs(drift)<=48.)&(residual<1.e-9)
    keep&=(angle<=1.5*RAD)&(precision<=1.)
    # One common distance unit equals a minute at the geometric mean speed.
    k1=np.sqrt(h/g)
    k2=1./k1
    keep&=(np.maximum(k1,k2)*150.<=180.)
    z=d.copy()
    for col,val in dict(tdb1=t,tdb2=s,years=year,lag_hours=drift,angle_deg=angle/RAD,
        sensitivity_min=precision,error_au=residual,scale1=k1*(1+dot(v,n)/C),
        scale2=k2*(1+dot(w,n)/C),bjd1=t+dot(a,n)/C,bjd2=s+dot(b,n)/C,
        nx=n[:,0],ny=n[:,1],nz=n[:,2]).items():z[col]=val
    if not keep.any():return
    offset=np.arange(-150.,151.,5.)/D
    pos1=o(t[keep,None]+k1[keep,None]*offset)
    pos2=o(s[keep,None]+k2[keep,None]*offset)
    dist=length(project(pos2-pos1,n[keep,None,:])).max(axis=1)
    z=z[keep].copy()
    z['divergence_min']=dist*D/np.minimum(g[keep],h[keep])
    return z[z.divergence_min<=5.]

def scan(step=3.):
    o=orbit()
    rows=[]
    total=0
    uniq=set()
    for j,(d,n,year,lo,hi,x,y) in enumerate(pairs(),1):
        grid=np.linspace(lo,hi,max(2,1+int(np.ceil((hi-lo)*24./step))))
        total+=len(d)
        uniq.update(d.tic)
        for k in range(0,len(d),256):
            result=cross(o,n[k:k+256],grid,year*YEAR)
            if result is None:continue
            i,t,s=result
            ok=(lo<=t)&(t<=hi)&(x<=s)&(s<=y)
            if not ok.any():continue
            idx=k+i[ok]
            z=evaluate(o,d.iloc[idx],n[idx],t[ok],s[ok],year)
            if z is not None and len(z):rows.append(z)
        if j%35==0:print(time.strftime('%H:%M:%S',time.gmtime()),j,total,len(uniq),sum(map(len,rows)),flush=True)
    v=pd.concat(rows,ignore_index=True)
    v=v.sort_values(['divergence_min','tic','tdb1','tdb2'])
    key=v[['tic','sector1','sector2','tdb1','tdb2']].round({'tdb1':7,'tdb2':7})
    v=v[~key.duplicated()]
    return v,dict(brackets=total,stars=len(uniq),crossings=len(v),distinct=v.tic.nunique())

def run():
    step=float(sys.argv[1]) if len(sys.argv)>1 else 3.
    d,counts=scan(step)
    print(counts,flush=True)
    d.to_csv(SCR/f'cross_{step:g}.csv',index=False,lineterminator='\n',float_format='%.15g')
    (SCR/f'counts_{step:g}.json').write_text(json.dumps(counts,indent=2)+'\n')
if __name__=='__main__':run()
