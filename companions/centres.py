"""Measure and calibrate the preregistered W3 minus W1 shifts on AllWISE Atlas images."""
from images import *
from scipy.optimize import least_squares
from scipy.spatial import cKDTree
from astropy.wcs import WCS

NSIM=99999


class Atlas:
    def __init__(self,code,band):
        img,h=fits.getdata(file(code,f"w{band}.fits"),header=True)
        self.image=img
        self.wcs=WCS(h,naxis=2)
        self.scale=np.sqrt(abs(np.linalg.det(self.wcs.pixel_scale_matrix)))*3600.
        self.sigma={1:6.1,3:6.5}[band]/(self.scale*np.sqrt(8*np.log(2)))

    def measure(self,ra,dec,radius,inject=None):
        x0,y0=self.wcs.all_world2pix(ra,dec,0)
        x0,y0=float(x0),float(y0)
        rr=radius/self.scale
        if min(x0,y0,self.image.shape[1]-1-x0,self.image.shape[0]-1-y0)<rr:
            return None
        yy,xx=np.mgrid[int(np.ceil(y0-rr)):int(y0+rr)+1,int(np.ceil(x0-rr)):int(x0+rr)+1]
        z=self.image[yy,xx]
        x,y=xx-x0,yy-y0
        ok=(x*x+y*y<=rr*rr)&np.isfinite(z)
        if ok.sum()<80:
            return None
        x,y,z=x[ok],y[ok],z[ok].astype(float)
        var=self.sigma**2
        def model(u,v):
            return np.exp(-.5*((x-u)**2+(y-v)**2)/var)
        def res(p):
            u,v,a,d,b,c=p
            return a*model(u,v)+d+b*x+c*y-z
        def jac(p):
            u,v,a=p[:3]
            g=model(u,v)
            return np.column_stack((a*(x-u)*g/var,a*(y-v)*g/var,g,np.ones_like(g),x,y))
        def fit():
            init=[0,0,max(.001,np.max(z)-np.median(z)),np.median(z),0.,0.]
            m=least_squares(res,init,jac=jac,bounds=([-8,-8,0,-np.inf,-np.inf,-np.inf],
                            [8,8,np.inf,np.inf,np.inf,np.inf]),x_scale="jac",max_nfev=120)
            if not m.success or m.x[2]<1e-6 or np.linalg.norm(m.x[:2])*self.scale>=4.:
                return None
            return m.x
        ans=fit()
        if ans is None:
            return None
        def position(p):
            r,d=self.wcs.all_pix2world(x0+p[0],y0+p[1],0)
            return np.array([((float(r)-ra+180)%360-180)*np.cos(np.deg2rad(dec)),float(d)-dec])*3600.
        if inject is not None:
            # Remove the fitted profile and insert an identical shifted profile
            # in the same noise realization, retaining the actual sky gradient.
            pos=position(ans)+inject
            x1,y1=self.wcs.all_world2pix(ra+pos[0]/3600./np.cos(np.deg2rad(dec)),dec+pos[1]/3600.,0)
            z+=ans[2]*(model(x1-x0,y1-y0)-model(*ans[:2]))
            new=fit()
            if new is None:
                return None
            return position(new)-position(ans)
        return position(ans)


def field(r,radius):
    code=r["code"]
    d=pd.read_csv(file(code,"allwise.csv"),dtype={"cc_flags":str})
    assert len(d)<50000
    ra,dec=num(r,"ra"),num(r,"dec")
    sky=np.deg2rad(d[["ra","dec"]].to_numpy())
    xyz=np.c_[np.cos(sky[:,0])*np.cos(sky[:,1]),np.sin(sky[:,0])*np.cos(sky[:,1]),np.sin(sky[:,1])]
    nn=cKDTree(xyz).query(xyz,k=2)[0][:,1]*180/np.pi*3600
    dist=sep(ra,dec,d.ra,d.dec)
    clean=((d.cc_flags.str[0]=="0")&(d.cc_flags.str[2]=="0")&(d.nb==1)&(d.ext_flg==0)&
           (d.w1snr>=10)&(d.w3snr>=3)&(d.w1mpro>=8)&(nn>9)&(dist>15)&(dist<=900))
    target=d.designation==r["designation"]
    assert target.sum()==1 and abs(float(d.loc[target,"w3mpro"].iloc[0])-num(r,"w3"))<.01
    w1,w3=Atlas(code,1),Atlas(code,3)
    p=np.array([num(r,"east"),num(r,"north")])
    data=[]
    for s in d[clean|target].itertuples():
        a=w1.measure(s.ra,s.dec,radius)
        b=w3.measure(s.ra,s.dec,radius)
        if a is None or b is None:
            continue
        dxy=b-a
        data.append(dict(code=code,name=s.designation,target=int(s.designation==r["designation"]),snr3=s.w3snr,
                    stellar=int(abs(s.w1mpro-s.w2mpro)<.3 and abs(s.w2mpro-s.w3mpro)<.8),
                    x1=a[0],y1=a[1],x3=b[0],y3=b[1],dx=dxy[0],dy=dxy[1]))
    m=pd.DataFrame(data)
    if not len(m) or not m.target.sum():
        return dict(code=code,radius=radius,status="failed"),[],None
    refs=m[m.target==0].copy()
    anchor=refs[refs.stellar==1]
    n=len(anchor)
    if n<10:
        anchor=refs
    if len(refs)<10:
        return dict(code=code,radius=radius,status="few"),[],None
    offset=anchor[["dx","dy"]].median().to_numpy()
    star=m[m.target==1].iloc[0]
    group=refs[refs.snr3.between(.5*star.snr3,2*star.snr3)]
    if len(group)<15:
        group=refs.loc[abs(np.log(refs.snr3/star.snr3)).sort_values().index[:30]]
    measured=np.array([star.dx,star.dy])-offset
    trials=group[["dx","dy"]].to_numpy()-offset
    diff=measured-p
    proj=trials@p/np.linalg.norm(p)
    along=measured@p/np.linalg.norm(p)
    weight=min(20.,1.08574/num(r,"w3_err"))**2
    nr=(1+np.sum(proj>=along))/(1+len(proj))
    out=dict(code=code,radius=radius,status="ok",primary=r["primary"],n_refs=len(refs),n_stellar=n,
             n_compare=len(group),snr3=star.snr3,cal_east=offset[0],cal_north=offset[1],
             predicted_east=p[0],predicted_north=p[1],east=measured[0],north=measured[1],
             discrepancy=np.linalg.norm(diff),along=along,scatter=1.4826*np.median(abs(proj-np.median(proj))),
             local_tail=nr,weight=weight)
    if radius==10:
        injections=[]
        for i,s in group.iterrows():
            rr=d.loc[d.designation==s["name"]].iloc[0]
            inj=w3.measure(rr.ra,rr.dec,radius,inject=p)
            if inj is not None:
                injections.append(inj)
        out["injected_n"]=len(injections)
        if injections:
            out["median_recovered_scale"]=np.median(np.asarray(injections)@p/(p@p))
    m["comparison"]=m.index.isin(group.index).astype(int)
    return out,m.to_dict("records"),(p,measured,weight,trials)


def joint(sets,radius):
    if len(sets)!=3 or any(s is None for s in sets):
        return dict(radius=radius,status="inconclusive")
    rng=np.random.default_rng(20261216)
    null=np.zeros(NSIM)
    angular=np.zeros(NSIM)
    obs=den=positive=0
    for p,d,w,t in sets:
        obs+=w*(d@p)
        den+=w*(p@p)
        positive+=int((d@p)>0)
        null+=w*((t@p)[rng.integers(len(t),size=NSIM)])
        angular+=w*np.linalg.norm(p)*np.linalg.norm(d)*np.cos(rng.uniform(0.,2*np.pi,NSIM))
    rank=lambda a:(1+np.sum(a>=obs))/(1+len(a))
    ok=rank(null)<=.05 and rank(angular)<=.05 and positive>=2 and .5<=obs/den<=1.5
    return dict(radius=radius,status="ok",score=obs,scale=obs/den,positive=positive,p_control=rank(null),
                p_angle=rank(angular),passes=int(ok))


def main():
    report,allrefs,tests=[],[],[]
    for radius in (10,12):
        sets=[]
        for r in sorted(load("positions.csv"),key=lambda v:v["primary"],reverse=True):
            code=r["code"]
            if not file(code,"w3.fits").exists():
                continue
            row,refs,items=field(r,radius)
            print(row,flush=True)
            report.append(row)
            if radius==10:
                allrefs.extend(refs)
            if r["primary"]=="1":
                sets.append(items)
        tests.append(joint(sets,radius))
        print(tests[-1],flush=True)
    save("measured.csv",report)
    save("image_controls.csv",allrefs)
    save("joint.csv",tests)


if __name__=="__main__":
    main()
