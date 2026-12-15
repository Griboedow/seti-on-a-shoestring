"""Sum calibrated image intensities without fitting pixel profiles or centroids."""
from compare import ROOT,np,pd,sp,save
from astropy.io import fits
from astropy.wcs import WCS
from astropy import log
log.setLevel('WARNING')
RADII=[2.25,1.75,2.75]
def frame(row):
    folder='binary' if row.id==sp.ID else row.origin
    file=ROOT.parent/folder/'scratch'/(row.key+'.fits')
    with fits.open(file,memmap=False) as ff:
        image=ff['IMAGE'].data.astype(float)
        flags=ff['FLAGS'].data.astype('i8')
        h=ff['IMAGE'].header
        assert h['BUNIT']=='MJy / sr'
        w=WCS(h,ff).celestial
        coords=w.all_pix2world([[row.x,row.y],[row.x+1,row.y],[row.x,row.y+1]],0)
        A=coords[1:]-coords[0]
        A[:,0]=((A[:,0]+180)%360-180)*np.cos(np.deg2rad(coords[0,1]))
        area=abs(np.linalg.det(np.radians(A)))*1.e9
    ok=np.isfinite(image)&((flags&~(1<<21))==0)
    y,x=np.indices(image.shape)
    x=x-row.x
    y=y-row.y
    d=np.hypot(x,y)
    sky_mask=ok&(d>=4.)&(d<=7.)
    if sky_mask.sum()<35:return []
    sky=np.median(image[sky_mask])
    total=(image-sky)*area
    a=d<3.6
    step=(np.arange(24)+.5)/24.-.5
    dsq=(x[a,None,None]+step[:,None])**2+(y[a,None,None]+step)**2
    rows=[]
    for rad in RADII:
        fraction=(dsq<rad*rad).mean(axis=(1,2))
        good=fraction>0
        if not ok[a][good].all() or abs(fraction.sum()-np.pi*rad**2)>.07:continue
        f=total[a][good]@fraction[good]
        if f<=0:continue
        rows.append(dict(key=row.key,id=row.id,radius=rad,sky=sky,aperture=f,area=area,
                         n_sky=int(sky_mask.sum()),core_pixels=int(good.sum())))
    return rows

def sources():
    early=sp.data()
    added=pd.read_csv(ROOT/'photometry.csv',dtype={'id':str})
    d=pd.concat([early.assign(origin='colour'),added.assign(origin='edge')],ignore_index=True)
    d=d[(d.det==6)&d.accepted].copy()
    assert d.key.is_unique
    return d

def measure():
    d=sources()
    rows=[]
    for i,r in enumerate(d.itertuples(),1):
        rows.extend(frame(r))
        if i%250==0:print('Images',i,len(d),flush=True)
    save(rows,'apertures.csv')
    print('Images',len(d),'retained aperture sums',len(rows),flush=True)

def analyse():
    x=sources()
    a=pd.read_csv(ROOT/'apertures.csv',dtype={'id':str})
    test=pd.read_csv(ROOT/'targets.csv',dtype={'id':str})
    out=[]
    for rad in RADII:
        for method in ['aperture','psf']:
            z=x.merge(a.loc[a.radius==rad,['key','id','aperture']],validate='one_to_one')
            if method=='aperture':z['mJy']*=z.aperture/z.flux
            pool=sp.pool(z,6)
            base=sp.spectrum(pool,6,.045)
            def contrast(star,rel,data):
                v=sp.within(data,6)
                mid=v.wave<=4.8
                nm,nr=int(mid.sum()),int((~mid).sum())
                ok=nm>=3 and nr>=3 and nr+nm>=7
                val=np.nan
                if ok:
                    r=v.mJy/base(v.wave)
                    val=r[~mid].median()/r[mid].median()-1.
                out.append(dict(id=star,release=rel,radius=rad,method=method,
                             reference=pool.id.nunique(),nmid=nm,nred=nr,eligible=ok,contrast=val))
            for star in test.id:contrast(star,'dr1',z[z.id==star])
            for rel in ['dr1','qr3']:contrast(sp.ID,rel,z[(z.id==sp.ID)&(z.release==rel)])
    q=pd.DataFrame(out)
    save(q,'paired.csv')
    rows=[]
    for (rad,method),g in q.groupby(['radius','method']):
        c=g[g.id!=sp.ID].dropna(subset=['contrast'])
        for r in g[g.id==sp.ID].itertuples():
            rows.append(dict(radius=rad,method=method,epoch=r.release,reference=r.reference,
                             nmid=r.nmid,nred=r.nred,contrast=r.contrast,n=len(c),
                             centre=c.contrast.median(),largest=c.contrast.max(),
                             at_least=int((c.contrast>=r.contrast).sum()) if r.eligible else np.nan))
    save(rows,'aperture_summary.csv')
    print(pd.DataFrame(rows).round(5).to_string(index=False),flush=True)

if __name__=='__main__':
    if not (ROOT/'apertures.csv').exists():measure()
    analyse()
