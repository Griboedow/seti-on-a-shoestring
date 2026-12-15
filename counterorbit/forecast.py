"""Approximate NEOWISE visit times and project out linear and seasonal biases."""
import json
from astropy.coordinates import get_body_barycentric
from astropy.time import Time
import numpy as np
from fetch import ROOT,pd,fetch

def project(r,dt):
    # Gaia DR4 equation 11.9, with dt measured in TCB days from the reference epoch.
    node,w,inc=np.radians([r.pos_ascending_node,r.arg_periastron,r.inclination])
    M=2.*np.pi*(dt-r.t_periastron)/r.period
    M=(M+np.pi)%(2*np.pi)-np.pi
    e=r.eccentricity
    E=M.copy()
    for _ in range(10):
        E-=(E-e*np.sin(E)-M)/(1.-e*np.cos(E))
    assert np.max(abs(E-e*np.sin(E)-M))<1.e-10
    x=np.cos(E)-e
    y=np.sqrt(1.-e*e)*np.sin(E)
    a=x*np.cos(w)-y*np.sin(w)
    b=(x*np.sin(w)+y*np.cos(w))*np.cos(inc)
    east=a*np.sin(node)+b*np.cos(node)
    north=a*np.cos(node)-b*np.sin(node)
    return r.semi_major_axis*np.column_stack([east,north])

def solar():
    times=Time(np.arange(56639.,60524.,2.),format='mjd',scale='utc')
    vector=get_body_barycentric('sun',times)-get_body_barycentric('earth',times)
    return times.tcb.jd,vector.xyz.value

def visits(r,sun):
    # Each zero of the dot product gives one quadrature.
    ra,dec=np.deg2rad([r.ra,r.dec])
    direction=np.array([np.cos(ra)*np.cos(dec),np.sin(ra)*np.cos(dec),np.sin(dec)])
    grid,xyz=sun
    u=direction@xyz
    i=np.where((u[1:]>0)!=(u[:-1]>0))[0]
    t=grid[i]-u[i]*(grid[i+1]-grid[i])/(u[i+1]-u[i])
    return t,np.sign(u[i+1]-u[i])

def residual(x,side,z):
    a=np.column_stack([np.ones(len(x)),(x-x.mean())/365.25,side])
    return z-a@np.linalg.lstsq(a,z,rcond=None)[0]

def forecast(r,sun):
    t,side=visits(r,sun)
    early=t<np.mean(sun[0][[0,-1]])
    dt=t-(2451545.+(r.ref_epoch-2000.)*365.25)
    orbit=project(r,dt)
    out={}
    for key,use in [('early',early),('late',~early)]:
        clean=residual(t[use],side[use],orbit[use])
        out[key+'_visits']=int(use.sum())
        out[key+'_norm_mas']=float(np.linalg.norm(clean))
    out['weakest']=min(out[x+'_norm_mas'] for x in ('early','late'))/20.
    return out

def run():
    d,digest=fetch()
    info=dict(rows=len(d),sha256=digest)
    q=d[~d.source_id.duplicated(keep=False)].copy()
    info['unique']=len(q)
    q=q.dropna(subset=['t_periastron','arg_periastron','pos_ascending_node','inclination'])
    assert (q.eccentricity>=0).all()
    q=q[(q.semi_major_axis_error>0)&(q.semi_major_axis>=10*q.semi_major_axis_error)
        &(q.parallax_error>0)&(q.parallax>=10*q.parallax_error)]
    info['angular']=len(q)
    q=q[(q.period_error>0)&(3000.*q.period_error/q.period**2<.1)].copy()
    info['stable']=len(q)
    sun=solar()
    a=pd.DataFrame([forecast(r,sun) for r in q.itertuples()],index=q.index)
    q=q.join(a).sort_values(['weakest','source_id'],ascending=[False,True])
    info['sensitivity']={str(x):int((q.weakest>=3.*x/20.).sum()) for x in (10,15,20,25,30,40)}
    info['proceed']=info['sensitivity']['20']>=10
    if info['proceed']:q[q.weakest>=3].to_csv(ROOT/'eligible.csv',index=False,lineterminator='\n')
    q[['source_id','semi_major_axis','period','phot_g_mean_mag']+list(a)].to_csv(
        ROOT/'forecast.csv',index=False,float_format='%.11g',lineterminator='\n')
    print(info)
    print(q[['source_id','semi_major_axis','period','phot_g_mean_mag','weakest']].head())
    (ROOT/'counts.json').write_text(json.dumps(info,indent=2)+'\n')

if __name__=='__main__':run()
