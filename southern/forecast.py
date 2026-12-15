"""Fomalhaut carrier predictions across two telescopes, before reading radio powers."""
from parkes import *
from astropy.coordinates import SkyCoord,EarthLocation,get_body_barycentric
from astropy.time import Time
import astropy.units as u
from astropy.constants import c,pc
from astropy.utils import iers
iers.conf.auto_download=False
PARKES=EarthLocation.from_geocentric(-4554231.5,2816759.1,-3454036.3,unit=u.m)
GBT=EarthLocation.from_geocentric(882589.638,-4924872.319,3943729.355,unit=u.m)
C=c.value
FRAMES=['inertial','compensated']
DF=1.4
OFFSETS=np.arange(-71428,71429)*DF
ROWS=15

def directions(mjd,site):
    # Fomalhaut A. SIMBAD Hipparcos 2007 motion, J2000 direction, 7.68 pc.
    t=Time(np.ravel(mjd),format='mjd',scale='utc',location=site)
    orig=SkyCoord('22h57m39.04625s','-29d37m20.0533s')
    a=orig.ra.rad;d=orig.dec.rad
    e=orig.cartesian.xyz.value
    x=np.array([-np.sin(a),np.cos(a),0.]);y=np.cross(e,x)
    dist=7.68*pc.value
    per_year=dist*np.deg2rad(1/3600000.)*(328.95*x-164.67*y)
    v=per_year/31557600.+6500.*e
    source=e*dist+(t.tdb.jyear[:,None]-2000.)*31557600.*v
    coord=SkyCoord(x=source[:,0]*u.m,y=source[:,1]*u.m,z=source[:,2]*u.m,
                   representation_type='cartesian',frame='icrs')
    observer=coord.radial_velocity_correction(obstime=t).to_value(u.m/u.s)
    pos,vel=site.get_gcrs_posvel(t)
    earth=get_body_barycentric('earth',t).xyz.to_value(u.m).T
    path=source-earth-pos.xyz.to_value(u.m).T
    n=path/np.linalg.norm(path,axis=1)[:,None]
    dv=(n-e)@v
    # Inertial oscillator with secular perspective motion. Alternative:
    # constant reception frequency at Earth's centre, keep site rotation.
    inertial=(1+observer/C)/(1+dv/(C+6500.))
    spin=(vel.xyz.to_value(u.m/u.s).T*n).sum(axis=1)
    compensated=1+spin/C
    return np.stack([inertial,compensated]).reshape((2,)+np.shape(mjd))

def pairs():
    q=catalog().merge(pd.read_csv(ROOT/'headers.csv'),validate='one_to_one').sort_values('mjd')
    assert (q.target==q.source_name).all() and (q.nt>=ROWS).all() and (q.foff>0).all()
    # Restrict to the consistent, full 700 MHz setup. The alternate setup
    # lacks the higher band and its reported duration exceeds the scan spacing.
    out=[]
    for j in range(len(q)-1):
        a,b=q.iloc[j],q.iloc[j+1]
        if not (a.target.endswith('_S') and b.target.endswith('_R')):continue
        if not (310<(b.tstart-a.tstart)*86400<390):continue
        if min(a.channels,b.channels)!=250609664:continue
        out.extend([a,b])
    q=pd.DataFrame(out).reset_index(drop=True)
    q['pair']=q.index//2
    q['day']=q.tstart.astype(int)
    q['split']=np.where(q.day.isin(sorted(q.day.unique())[:4]),'early','late')
    assert q.key.is_unique and (q.groupby('pair').day.nunique()==1).all()
    return q

def anchors():
    a=pd.read_csv(ROOT.parent/'network'/'selected.csv')
    a=a[a.name=='HIP113368'].sort_values('freq').reset_index(drop=True)
    assert a.freq.to_list()==[1525194300,1697599378] and a.quiet.all()
    return a

def prepare():
    q=pairs()
    a=anchors()
    t=q.tstart.to_numpy()[:,None,None]+q.tsamp.to_numpy()[:,None,None]*(
        np.arange(ROWS)[None,:,None]+np.array([0.,.5,1.])[None,None,:])/86400
    receiver=directions(t,PARKES)
    anchor=directions(a.mjd.to_numpy(),GBT)
    ratio=receiver[:,None,:,:,:]/anchor[:,:,None,None,None]
    out=[]
    for i,r in q.iterrows():
        for j,h in a.iterrows():
            center=h.freq*2
            track=ratio[:,j,i]
            lo=(center+OFFSETS[0])*track.min()
            hi=(center+OFFSETS[-1])*track.max()
            dnu=r.foff*1.e6
            idx0=int(np.floor((lo-1e6*r.fch1)/dnu))-2048
            idx1=int(np.ceil((hi-1e6*r.fch1)/dnu))+2048
            assert idx0>0 and idx1<r.channels and idx1-idx0<1048576
            n=idx1//r.channel_chunk-idx0//r.channel_chunk+1
            out.append(dict(key=r.key,pair=r.pair,day=r.day,source=r.target,split=r.split,band=j,
                anchor_row=h.row,anchor_hz=h.freq,anchor_drift=h.drift,anchor_mjd=h.mjd,
                start_inertial=track[0,0,0]*center,stop_inertial=track[0,-1,-1]*center,
                start_compensated=track[1,0,0]*center,stop_compensated=track[1,-1,-1]*center,
                first=idx0,stop=idx1,chunks_per_integration=n))
    forecast=pd.DataFrame(out)
    forecast.to_csv(ROOT/'forecast.csv',index=False,float_format='%.15g')
    np.savez(SCR/'paths.npz',ratio=ratio,t=t,anchor=anchor)
    print(q.groupby(['split','day']).size().to_string())
    print(forecast.groupby('band').agg({'first':'min','stop':'max','chunks_per_integration':'sum',
        'start_inertial':['min','max'],'start_compensated':['min','max']}).to_string())
    print('Physical chunks',forecast.chunks_per_integration.sum()*ROWS)
if __name__=='__main__':prepare()
