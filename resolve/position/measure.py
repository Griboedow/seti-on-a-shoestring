"""Measure the Gaia to K2 position correction on independent nearby stars."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
sys.path.insert(0,str(ROOT.parent/'host'))
from shape import fetch, np, fits, pd, map_coordinates
from astropy.wcs import WCS
from concurrent.futures import ThreadPoolExecutor
import hashlib,requests,time

TAP='https://gea.esac.esa.int/tap-server/tap/sync'
BASE='https://stpubdata.s3.amazonaws.com/k2/public/target_pixel_files/c15/'
STAR=249706694
B=6254212221163829376


def catalog(release):
    name=SCR/(release+'.csv')
    if not name.exists():
        r='0.49' if release=='dr3' else '0.004'
        q=(f'SELECT source_id,ra,dec,pmra,pmdec,parallax,ref_epoch,phot_g_mean_mag,bp_rp FROM gaia{release}.gaia_source '
           "WHERE phot_g_mean_mag<18 AND 1=CONTAINS(POINT('ICRS',ra,dec),"
           f"CIRCLE('ICRS',234.27559,-19.14292,{r}))")
        req=requests.get(TAP,params=dict(QUERY=q,REQUEST='doQuery',FORMAT='csv',LANG='ADQL',MAXREC=100000),timeout=90)
        req.raise_for_status()
        assert req.content.startswith(b'source_id')
        name.write_bytes(req.content)
    g=pd.read_csv(name).sort_values('source_id').reset_index(drop=True)
    fac=(2017.8-g.ref_epoch)/3.6e6
    g['a']=g.ra+fac*g.pmra.fillna(0)/np.cos(np.deg2rad(g.dec))
    g['d']=g.dec+fac*g.pmdec.fillna(0)
    return g


def get(epic):
    name=f'ktwo{epic}-c15_lpd-targ.fits.gz'
    loc=SCR/name
    url=BASE+f'{epic//100000*100000}/{epic%100000//1000*1000:05d}/'+name
    if not loc.exists():
        for k in range(4):
            try:
                r=requests.get(url,timeout=(15,100))
                r.raise_for_status()
                assert r.content.startswith(b'\x1f\x8b')
                loc.write_bytes(r.content)
                break
            except (requests.RequestException,AssertionError):
                if k==3: raise
                time.sleep(2**k)
    return loc


def patterns():
    with fits.open(fetch()[1]) as hd:
        nodes=[1,4,5]
        mat=np.array([[hd[k].header['CRVAL1P'],hd[k].header['CRVAL2P'],1] for k in nodes])
        coeff=np.linalg.solve(mat.T,[550,231,1])
        p={str(k):hd[k].data.astype(float) for k in nodes}
        p['linear']=sum(w*p[str(k)] for w,k in zip(coeff,nodes))
    return p


def fit(profile,x,y,xx,yy,flux):
    def predict(x,y):
        pos=[(yy-y[:,None])*50+274.5,(xx-x[:,None])*50+274.5]
        img=np.maximum(map_coordinates(profile,pos,order=1,mode='constant'),0.)
        return img/img.sum(axis=1,keepdims=True)
    x=x.copy()
    y=y.copy()
    z=flux/flux.sum(axis=1,keepdims=True)
    for k in range(8):
        p=predict(x,y)
        d=np.stack([(predict(x+.001,y)-p)*1000,(predict(x,y+.001)-p)*1000],axis=1)
        w=1/(.002+np.maximum(z,0))
        M=(d*w[:,None,:])@d.transpose(0,2,1)
        rhs=d@(w*(z-p))[:,:,None]
        step=np.linalg.solve(M,rhs)[:,:,0]
        x+=np.clip(step[:,0],-.15,.15)
        y+=np.clip(step[:,1],-.15,.15)
    return x,y,abs(z-predict(x,y)).sum(axis=1)


def position(g,hdr):
    return WCS(hdr).all_world2pix([[g.a,g.d]],0)[0]


def run(rec,g,p):
    loc=get(rec.epic)
    out=dict(epic=rec.epic,kp=rec.kp,radius=rec.radius,sha256=hashlib.sha256(loc.read_bytes()).hexdigest())
    with fits.open(loc) as hd:
        hdr=hd[0].header
        assert hdr['CHANNEL']==42 and hdr['KEPLERID']==rec.epic
        a,d=hdr['RA_OBJ'],hdr['DEC_OBJ']
        sep=3600*np.hypot((g.a-a)*np.cos(np.deg2rad(d)),g.d-d)
        star=g.loc[sep.idxmin()]
        sid=int(g.loc[sep.idxmin(),'source_id'])
        around=3600*np.hypot((g.a-star.a)*np.cos(np.deg2rad(star.d)),g.d-star.d)
        near=g[(around<12)&(g.source_id!=sid)]
        delta=(near.phot_g_mean_mag-star.phot_g_mean_mag).min()
        out.update(sep=sep.min(),source_id=str(sid),ra=star.a,dec=star.d,
                   G=star.phot_g_mean_mag,parallax=star.parallax,nearest_dmag=delta)
        if sep.min()>2.5 or not np.isfinite(star.pmra+star.pmdec) or delta<4:
            return dict(**out,reason='catalog'),[]
        x0,y0=position(star,hd[2].header)
        m=(hd[2].data&1)>0
        yy,xx=np.nonzero(m)
        data=hd[1].data
        a,b=data['POS_CORR1'].astype(float),data['POS_CORR2'].astype(float)
        idx=np.flatnonzero((data['QUALITY']==0)&np.isfinite(a+b))
        idx=idx[np.linspace(0,len(idx)-1,min(len(idx),64)).round().astype(int)]
        flux=data['FLUX'][idx][:,m].astype(float)
        ok=np.isfinite(flux).all(1)&(flux.sum(1)>0)
        idx,flux=idx[ok],flux[ok]
        out.update(x0=x0,y0=y0,n=len(idx),peak=flux.max(initial=0))
        if len(idx)<32 or out['peak']>175000:
            return dict(**out,reason='flux'),[]
        x,y=x0+a[idx],y0+b[idx]
        rows=[]
        for key,image in p.items():
            fx,fy,error=fit(image,x,y,xx,yy,flux)
            dx,dy=fx-x,fy-y
            rows.extend(dict(epic=rec.epic,prf=key,cadence=c,dx=i,dy=j,misfit=e)
                        for c,i,j,e in zip(data['CADENCENO'][idx],dx,dy,error))
        return dict(**out,reason='fit'),rows


def store(frame,name):
    frame.to_csv(ROOT/(name+'.csv'),index=False,float_format='%.13g')


def main():
    s=pd.read_csv(ROOT.parent/'neighbors/geometry.csv')
    s['radius']=np.hypot(s.left+(s.width-1)/2-550,s.bottom+(s.height-1)/2-231)
    s=s[s.kp.between(11,14.5)&(s.radius<=400)]
    g=catalog('dr3')
    h=catalog('dr4')
    p=patterns()
    stars,exposures=[],[]
    with fits.open(fetch()[0]) as hd:
        for catalog_name,ref in [('DR3',g),('DR4',h)]:
            for sid in [B+640,B]:
                target=ref.loc[ref.source_id==sid].iloc[0]
                x,y=position(target,hd[2].header)
                stars.append(dict(release=catalog_name,source_id=str(sid),ra=target.a,dec=target.d,
                                  pmra=target.pmra,pmdec=target.pmdec,parallax=target.parallax,x=x,y=y))
    store(pd.DataFrame(stars),'binary')
    print(len(s),'stamps,',len(g),'catalog stars',flush=True)
    with ThreadPoolExecutor(5) as pool:
        out=list(pool.map(lambda rec:run(rec,g,p),s.itertuples()))
    cens=pd.DataFrame([info for info,rows in out])
    if (ROOT/'stars.csv').exists():
        assert cens.sha256.tolist()==pd.read_csv(ROOT/'stars.csv').sha256.tolist()
    store(cens,'stars')
    exposures=pd.DataFrame([x for info,rows in out for x in rows])
    exposures.to_csv(ROOT/'matches.csv.gz',index=False,float_format='%.11g',compression={'method':'gzip','mtime':0})
    med=exposures.groupby(['epic','prf'],as_index=False)[['dx','dy','misfit']].median()
    med=med.merge(cens[['epic','radius']],on='epic')
    med['accepted']=med.misfit<.25
    store(med,'offsets')
    print(cens.reason.value_counts())
    print(med[med.accepted].groupby('prf')[['dx','dy','misfit']].agg(['min','median','max','count']).round(4))

if __name__=='__main__':
    main()
