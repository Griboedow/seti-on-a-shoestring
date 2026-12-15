"""Predicted barycentric arrivals from an independent catalogue of distant clocks."""
import re
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree
from astropy.coordinates import SkyCoord,get_body_barycentric
from astropy import units as u
from astropy.constants import c,pc
from astropy.cosmology import Planck18
from astropy.time import Time
from metadata import ROOT,CACHE,zero_point,NSECTOR

DAY=86400.
YEAR=365.25
PC_DAY=pc.value/c.value/DAY
KMS_PC_DAY=DAY*1000/pc.value
J2016=Time('J2016.0',scale='tdb').jd-2457000.
AS=np.deg2rad(1/3600)


def direction(ra,dec):
    a,d=np.deg2rad(ra),np.deg2rad(dec)
    return np.column_stack((np.cos(a)*np.cos(d),np.sin(a)*np.cos(d),np.sin(d)))


def clocks():
    s=pd.read_csv(CACHE/'swift_all.tsv',sep='\t',dtype=str)
    s.columns=['burst','ut','trigger','bat_ra','bat_dec','duration','fluence','ferr','peak',
               'xra','xdec','x90','ura','udec','u90','ztext']
    out=[]
    for z in s.itertuples():
        match=re.match(r'^([0-9]+\.[0-9]+)',z.ztext.strip())
        if not match or float(match[1])<.05:continue
        row=dict(burst=z.burst,trigger=z.trigger,z=float(match[1]))
        for k in ('duration','fluence','ferr','peak'):row[k]=pd.to_numeric(getattr(z,k),errors='coerce')
        if not (row['fluence']>0 and row['peak']>0 and 0<row['duration']<=600.):continue
        dt='20'+z.burst[:2]+'-'+z.burst[2:4]+'-'+z.burst[4:6]+'T'+z.ut
        if not ('2005-01-01'<=dt<'2025-01-01'):continue
        positions=[]
        for inst in ['x','u']:
            rad=pd.to_numeric(getattr(z,inst+'90'),errors='coerce')
            if not (0<rad<=5.):continue
            try:
                co=SkyCoord(getattr(z,inst+'ra'),getattr(z,inst+'dec'),unit=(u.hourangle,u.deg))
            except (TypeError,ValueError):continue
            positions.append((rad,inst,co))
        if not positions:continue
        if len(positions)>1 and positions[0][-1].separation(positions[1][-1]).arcsec>5:continue
        rad,inst,co=min(positions,key=lambda p:p[0])
        row.update(utc=dt,ra=co.ra.deg,dec=co.dec.deg,r90_arcsec=rad,position={'x':'XRT','u':'UVOT'}[inst])
        out.append(row)
    q=pd.DataFrame(out).sort_values('utc').reset_index(drop=True)
    t=Time(q.utc.to_list(),format='isot',scale='utc')
    er=get_body_barycentric('earth',t).xyz.to_value(u.m).T
    q['ssb_btjd']=t.tdb.jd-2457000.+(er*direction(q.ra,q.dec)).sum(axis=1)/c.value/DAY
    q['distance_pc']=Planck18.comoving_distance(q.z.to_numpy()).to_value(u.pc)
    q['bright']=(q.fluence>=50)|(q.peak>=5)
    q['very_bright']=(q.fluence>=100)|(q.peak>=10)
    q.to_csv(ROOT/'clocks.csv',index=False,float_format='%.14g')
    return q


def coverage():
    q=pd.read_csv(CACHE/'sectorsq.txt',comment='#',parse_dates=['Start Time','End Time'])
    q['dt']=(q['End Time']-q['Start Time']).dt.total_seconds()/DAY
    q=q[(q.dt>0)&(q.Sector<=NSECTOR)]
    x=q.groupby('Sector').agg(start=('Start Time','min'),end=('End Time','max'),days=('dt','sum'))
    for k in ('start','end'):
        x[k]=Time(x[k].to_numpy(dtype='datetime64[ns]'),scale='utc').tdb.jd-2457000.
    x['span']=x.end-x.start
    x['mid']=.5*(x.start+x.end)
    x['use']=(x.days>=18)&(x.span.between(20,33))
    x.to_csv(ROOT/'spans.csv',float_format='%.13g')
    return x


def catalog():
    g=pd.read_csv(CACHE/'nearby.csv').sort_values('source_id')
    g['zp']=zero_point(g)
    g['px']=g.parallax-g.zp
    g['pc']=1e3/g.px
    g['epx']=np.hypot(g.parallax_error*1.15,.020)
    g['vr']=g.radial_velocity.fillna(0.)
    g['evr']=np.hypot(g.radial_velocity_error.fillna(60.),2.)
    g=g[(g.pc<=100)&np.isfinite(g.zp)&g.nu_eff_used_in_astrometry.between(1.1,1.9)].copy()
    return g.reset_index(drop=True)


def state(g):
    a,d=np.deg2rad(g.ra.to_numpy()),np.deg2rad(g.dec.to_numpy())
    unit=direction(g.ra,g.dec)
    e=np.column_stack((-np.sin(a),np.cos(a),np.zeros(len(g))))
    n=np.cross(unit,e)
    dist=g.pc.to_numpy()
    pos=unit*dist[:,None]
    tang=(e*g.pmra.to_numpy()[:,None]+n*g.pmdec.to_numpy()[:,None])*AS/1000/YEAR
    speed=g.vr.to_numpy()*KMS_PC_DAY
    vel=tang*dist[:,None]+unit*(speed/(1+speed*PC_DAY))[:,None]
    return pos,vel


def delay(p,n,D):
    r=np.linalg.norm(p,axis=1)
    proj=(p*n).sum(axis=1)
    b2=np.maximum(0,(r-proj)*(r+proj))
    z=D-proj
    curved=b2/(np.hypot(z,np.sqrt(b2))+z)
    return (r-proj+curved)*PC_DAY,curved*PC_DAY


def forecast(g,q):
    # Preselect delays from the reference positions, with ample margin for
    # stellar motion and curvature. The exact solution follows for every pair.
    gpos,gvel=state(g)
    h=direction(q.ra,q.dec)
    z=q.ssb_btjd.to_numpy()
    pairs=[]
    for i in range(0,len(g),4096):
        loc=gpos[i:i+4096]
        arrivals=z[None,:]+PC_DAY*(np.linalg.norm(loc,axis=1)[:,None]-loc@h.T)
        a,b=np.where((arrivals>1200)&(arrivals<4100)&(arrivals>z[None,:]+50))
        pairs.append(np.column_stack([a+i,b]))
    a,b=np.concatenate(pairs).T
    out=[]
    for k in range(0,len(a),100000):
        ii,jj=a[k:k+100000],b[k:k+100000]
        st=g.iloc[ii]
        ev=q.iloc[jj]
        pos,vel,dirn=gpos[ii],gvel[ii],h[jj]
        dist=ev.distance_pc.to_numpy()
        initial=z[jj]+delay(pos,dirn,dist)[0]
        t=initial.copy()
        for _ in range(4):
            src=pos+vel*(t-J2016)[:,None]
            dt,curv=delay(src,dirn,dist)
            t=z[jj]+dt
        arc=np.linalg.norm(np.cross(src,dirn),axis=1)
        sd_omega=np.hypot(ev.r90_arcsec.to_numpy()/np.sqrt(2*np.log(10.)),.25)*AS
        sd_burst=arc*PC_DAY*sd_omega
        sd_pm=arc*PC_DAY*AS*.001*np.hypot(st.pmra_error,st.pmdec_error).to_numpy()*np.abs(t-J2016)/YEAR
        sd_dist=dt*st.epx.to_numpy()/st.px.to_numpy()
        sd_vr=dt*np.abs(t-J2016)*st.evr.to_numpy()*KMS_PC_DAY/st.pc.to_numpy()
        sd_clock=np.hypot(120.,ev.duration.to_numpy())/DAY
        sd=np.sqrt(sd_dist**2+sd_burst**2+sd_vr**2+sd_pm**2+sd_clock**2+curv**2)
        out.append(pd.DataFrame(dict(star=ii,clock=jj,tc=t,delay_d=dt,curvature_s=curv*DAY,
                        motion_h=(t-initial)*24,sd_pos_d=sd_burst,sd_plx_d=sd_dist,
                        sd_pm_s=sd_pm*DAY,sd_vr_s=sd_vr*DAY,sd_t_d=sd,
                        angle_deg=np.rad2deg(np.arccos(np.clip((src*dirn).sum(axis=1)/np.linalg.norm(src,axis=1),-1,1))))))
    return pd.concat(out,ignore_index=True)


def tess_links(g,span):
    f=CACHE/'crossmatch.csv.gz'
    if f.exists():return pd.read_csv(f)
    pos,vel=state(g)
    out=[]
    for i,x in span[span.use].iterrows():
        sel=pd.read_csv(CACHE/f'sector_{i:03}.csv',comment='#')
        sel=sel[sel.Tmag.between(6,14)&np.isfinite(sel.RA+sel.Dec)].copy()
        src=pos+vel*(x.mid-J2016)
        src/=np.linalg.norm(src,axis=1)[:,None]
        sep,idx=cKDTree(src).query(direction(sel.RA,sel.Dec),k=2)
        sel['star']=idx[:,0]
        sel['separation']=sep[:,0]/AS
        sel['second']=sep[:,1]/AS
        sel['sector']=i
        sel=sel[(sel.separation<1.)&(sel.second>20.)]
        sel=sel[~sel.star.duplicated(keep=False)]
        out.append(sel)
    y=pd.concat(out,ignore_index=True)
    y.to_csv(f,index=False,float_format='%.14g')
    return y


def table():
    q=clocks()
    g=catalog()
    span=coverage()
    ev=forecast(g,q)
    s=tess_links(g,span)
    print('Clocks',len(q),q.bright.sum(),q.very_bright.sum(),'stars',len(g),'pairs',len(ev),
          'visits',len(s),'targets',s.TICID.nunique(),flush=True)
    x=s.merge(ev,on='star').merge(span,left_on='sector',right_index=True)
    x=x[(x.tc>=x.start)&(x.tc<=x.end)&(x.delay_d>=90)].copy()
    x=x.merge(g,left_on='star',right_index=True).merge(q.add_prefix('grb_'),left_on='clock',right_index=True)
    x=x.sort_values(['source_id','tc']).reset_index(drop=True)
    x.to_csv(CACHE/'predictions_all.csv.gz',index=False,float_format='%.14g')
    for threshold in (.25,.5,1.,1.5,2.,3.,5.,8.,12.):
        a=x[x.sd_t_d<=threshold]
        b=a[a.grb_bright]
        print('sigma <=',threshold,'total',len(a),'bright',len(b),'bright pairs',int(b.source_id.value_counts().gt(1).sum()),
              'very bright',a.grb_very_bright.sum(),'individual clocks',b.clock.nunique())
    return x


if __name__=='__main__':table()
