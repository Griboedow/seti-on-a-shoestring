"""Test a stationary contaminant at the old binary position with late W2 images."""
import gzip
import io
from concurrent.futures import ThreadPoolExecutor
import numpy as np
import pandas as pd
import requests
from astropy.table import Table
from astropy.io import fits
from astropy.wcs import WCS
from scipy.ndimage import map_coordinates,distance_transform_edt,spline_filter
from visits import catalogues
from images import LHS,centers
from audit import ROOT,DATA,objects

def catalogue(s):
    p=DATA/'neo_lhs.tbl'
    if not p.exists():
        query=dict(catalog='neowiser_p1bs_psd',spatial='cone',objstr=f'{s.ra10:.8f} {s.dec10:+.8f}',
                 radius=21,radunits='arcsec',outfmt=1,
                 selcols='ra,dec,mjd,scan_id,frame_num,w1mpro,w1sigmpro,w2mpro,w2sigmpro,w2snr,w2rchi2,cc_flags,ph_qual,sso_flg,qual_frame,moon_masked')
        v=requests.get('https://irsa.ipac.caltech.edu/cgi-bin/Gator/nph-query',params=query,timeout=75)
        v.raise_for_status()
        p.write_bytes(v.content)
    m=Table.read(p,format='ascii.ipac').to_pandas()
    m['year']=2000+(m.mjd-51544.5)/365.25
    m['off']=np.hypot((m.ra-s.ra10)*3600*np.cos(np.radians(s.dec10))-(m.year-2010.5)*s.pmRA/1000,
                      (m.dec-s.dec10)*3600-(m.year-2010.5)*s.pmDE/1000)
    m['track']=m.off<2.5
    m['clean']=(m.cc_flags.str[1]=='0')&(m.moon_masked.str[1]=='0')&(m.sso_flg==0)&(m.qual_frame>0)
    m=m.sort_values('mjd')
    m.to_csv(ROOT/'neowise.csv',index=False,float_format='%.11g')
    return m[m.track&m.clean&(m.year>=2023)&(m.qual_frame==10)].copy()

def cutout(r,s):
    stem=f'{r.scan_id}{r.frame_num:03d}-w2-int-1b.fits'
    p=DATA/('late_'+stem+'.gz')
    if not p.exists():
        url=f'https://irsa.ipac.caltech.edu/ibe/data/wise/neowiser/p1bm_frm/{r.scan_id[-2:]}/{r.scan_id}/{r.frame_num:03d}/{stem}'
        for i in range(3):
            try:
                v=requests.get(url,params={'center':f'{s.ra10:.8f},{s.dec10:.8f}','size':'296pix'},timeout=65)
                v.raise_for_status()
                body=v.content
                if body[:2]==b'\x1f\x8b':
                    body=gzip.decompress(body)
                assert fits.getdata(io.BytesIO(body)).ndim==2
                p.write_bytes(gzip.compress(body,mtime=0))
                break
            except Exception:
                if i==2:
                    raise
    return p

def run():
    s=objects().query('id == @LHS').iloc[0]
    d=catalogue(s)
    print('Clean late W2 frames',len(d),flush=True)
    with ThreadPoolExecutor(2) as ex:
        jobs=[ex.submit(cutout,r,s) for r in d.itertuples()]
        for j in jobs:
            j.result()
    measure(s,d)

def measure(s,d):
    fields=Table.read(DATA/'lhs_field.tbl',format='ascii.ipac').to_pandas()
    controls=fields[(fields.dist>100)&(fields.w2mpro.between(7.5,9.3))&
                    (fields.cc_flags=='0000')].sort_values('dist').head(2)
    nearby=pd.read_csv(ROOT/'allwise.csv').query('id == @LHS').sort_values('offset').iloc[1]
    rows=[]
    search=[]
    # A shifted copy of the real target core checks recovery with a different
    # template from the one used for fitting. The truncation excludes the wings.
    injected=.034
    for r in d.itertuples():
        a,h=fits.getdata(cutout(r,s),header=True)
        w=WCS(h)
        original=np.array(w.world_to_pixel_values(s.ra10,s.dec10))
        target=np.array(w.world_to_pixel_values(r.ra,r.dec))
        second=np.array(w.world_to_pixel_values(nearby.ra,nearby.dec))
        yy,xx=np.indices(a.shape)
        dx=xx-target[0]
        dy=yy-target[1]
        take=(np.hypot(dx,dy)<8)&np.isfinite(a)
        if take.sum()<170:
            continue
        x,y=dx[take],dy[take]
        signal=a[take]
        tx,ty=np.rint(target).astype(int)
        patch=a[ty-15:ty+16,tx-15:tx+16].astype(float)
        patch=patch[tuple(distance_transform_edt(~np.isfinite(patch),return_distances=False,return_indices=True))]
        sy,sx=np.indices(patch.shape)
        patch=patch-np.median(patch)
        patch[np.hypot(sx-15+tx-target[0],sy-15+ty-target[1])>3.5]=0
        injection=map_coordinates(patch,[15+y+target[1]-ty-(original-target)[1],
                                        15+x+target[0]-tx-(original-target)[0]],order=3)
        for ref in controls.itertuples():
            u=np.array(w.world_to_pixel_values(ref.ra,ref.dec))
            if np.min([u[0],u[1],a.shape[1]-u[0],a.shape[0]-u[1]])<18:
                continue
            info=centers(a,h,ref.ra,ref.dec,3)
            if info['offset']>2 or info['peak']<50 or not 4.5<info['width']<8.5:
                continue
            u=u+np.linalg.solve(w.pixel_scale_matrix,np.array([info['east'],info['north']])/3600)
            ix,iy=np.rint(u).astype(int)
            chip=a[iy-17:iy+18,ix-17:ix+18].astype(float)
            valid=np.isfinite(chip)
            if not valid[15:20,15:20].all():
                continue
            nearest=distance_transform_edt(~valid,return_distances=False,return_indices=True)
            chip=chip[tuple(nearest)]
            coeff=spline_filter(chip-np.median(chip),order=3)
            def profile(t):
                return map_coordinates(coeff,[17+y+u[1]-iy-t[1],17+x+u[0]-ix-t[0]],
                                       order=3,prefilter=False)
            center=profile([0,0])
            # Derivatives absorb a small registration error of the moving star.
            nuisance=np.column_stack([center,profile([.1,0])-profile([-.1,0]),
                profile([0,.1])-profile([0,-.1]),profile(second-target),np.ones(len(x)),x,y])
            p=original-target
            for east in range(-5,6):
                for north in range(-5,6):
                    if east**2+north**2>25:
                        continue
                    delta=p+np.linalg.solve(w.pixel_scale_matrix,np.array([east,north])/3600)
                    design=np.column_stack([nuisance,profile(delta)])
                    coef=np.linalg.lstsq(design,signal,rcond=None)[0]
                    search.append(dict(scan=r.scan_id,frame=r.frame_num,reference=ref.designation,
                                       east=east,north=north,ratio=coef[-1]/coef[0]))
            for angle in range(0,360,30):
                theta=np.deg2rad(angle)
                t=np.array([[np.cos(theta),-np.sin(theta)],[np.sin(theta),np.cos(theta)]])@p
                if angle and np.linalg.norm(t-(second-target))*2.75<7:
                    continue
                design=np.column_stack([nuisance,profile(t)])
                coef=np.linalg.lstsq(design,signal,rcond=None)[0]
                trial=np.linalg.lstsq(design,signal+injected*injection,rcond=None)[0]
                rows.append(dict(scan=r.scan_id,frame=r.frame_num,mjd=r.mjd,year=r.year,
                    reference=ref.designation,angle=angle,ratio=coef[-1]/coef[0],
                    injected_result=trial[-1]/trial[0] if angle==0 else np.nan,
                    nearby=coef[3]/coef[0],target_over_ref=coef[0],
                    error=np.std(signal-design@coef)/np.max(center)/coef[0]))
    f=pd.DataFrame(rows)
    f.to_csv(ROOT/'late_fits.csv',index=False,float_format='%.9g')
    grid=pd.DataFrame(search).groupby(['scan','frame','east','north']).ratio.median().reset_index()
    grid=grid.groupby(['east','north']).ratio.agg(['size','median','std']).reset_index()
    grid.to_csv(ROOT/'late_grid.csv',index=False,float_format='%.9g')
    print('Grid maximum',grid.loc[grid['median'].idxmax()].to_dict())
    print('Injected median',f.loc[f.angle==0,'injected_result'].median())
    print(f[f.angle==0].groupby('reference')[['ratio','nearby','target_over_ref']].agg(['size','median','std']).round(5).to_string())
    g=f.groupby(['scan','frame','year','angle']).ratio.median().reset_index()
    print(g.groupby('angle').ratio.agg(['size','median','std']).round(5).to_string())
    print(g[g.angle==0].groupby(np.floor(g.year*2)/2).ratio.agg(['size','median','std']).round(5).to_string())

if __name__=='__main__':
    run()
