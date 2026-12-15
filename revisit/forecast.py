"""Forward the observed MLc1 profile to the next L-band visit to the same star."""
from pathlib import Path
import numpy as np
import pandas as pd
import astropy.units as u
from astropy.coordinates import SkyCoord,EarthLocation
from astropy.time import Time
from astropy.utils import iers
iers.conf.auto_download=False
ROOT=Path(__file__).resolve().parent
SCR=ROOT/'scratch'
SCR.mkdir(exist_ok=True)
GBT=EarthLocation.from_geodetic(-79.839835*u.deg,38.433121*u.deg,807.43*u.m)
SKY=SkyCoord(43.1354*u.deg,-12.7703*u.deg)
C=299792458.
hdr=pd.read_csv(ROOT.parent/'ridges'/'headers.csv')
first=hdr[hdr.candidate=='mlc1'].sort_values('scan').reset_index(drop=True)
last=hdr[hdr.candidate=='mlc7'].sort_values('scan').reset_index(drop=True)
p=pd.read_csv(ROOT.parent/'fastdrift'/'profiles.csv').query("candidate=='mlc1'").sort_values('scan')
step=-float(first.foff.iloc[0])*1.e6
dt=float(first.tsamp.iloc[0])
top=float(first.fch1.iloc[0])*1.e6
N=2**20

def correction(mjd):
    return SKY.radial_velocity_correction(kind='barycentric',location=GBT,
            obstime=Time(mjd,format='mjd',scale='utc')).to_value(u.m/u.s)

def forecast():
    a=first.tstart.to_numpy()[::2]+8*dt/86400
    b=last.tstart.to_numpy()[::2]+8*dt/86400
    assert len(a)==len(b)==3
    F=p.offset_hz.to_numpy()+first.mid_MHz.iloc[0]*1.e6
    D=p.slope.to_numpy()
    # Match the same phase within each observed visit, including the changing
    # observatory velocity at the beginning and end of an integration.
    rows=[]
    for frame in ('sky','receiver'):
        def mid(times):
            z=(times-a)*86400
            f=F+D*z
            if frame=='sky':
                f=f*(1+correction(b+z/86400)/C)/(1+correction(times)/C)
            return f
        target=mid(a)
        speed=(mid(a+60/86400)-mid(a-60/86400))/120
        times=(last.tstart.to_numpy()-last.tstart.iloc[0])*86400
        for j,t in enumerate(times):
            v=j//2
            if j%2==0:
                f,d,s=target[v],speed[v],p.sigma_hz.iloc[v]
            elif j==5:
                d=speed[-1]
                f=target[-1]+(t-times[4])*d
                s=np.median(p.sigma_hz)
            else:
                d=(target[v+1]-target[v])/(times[j+1]-times[j-1])
                f=target[v]+(t-times[j-1])*d
                s=np.median(p.sigma_hz)
            rows.append(dict(frame=frame,scan=j,source=last.source.iloc[j],start_mjd=last.tstart.iloc[j],
                    first_epoch_hz=F[v] if j%2==0 else np.nan,mid_hz=f,slope_hz_s=d,sigma_hz=s,
                    block=int((top-f)/step)//N,first_v_m_s=correction(a)[v] if j%2==0 else np.nan,
                    next_v_m_s=correction(b)[v] if j%2==0 else np.nan))
    df=pd.DataFrame(rows)
    assert df.block.nunique()==1
    return df

if __name__=='__main__':
    df=forecast()
    df.to_csv(ROOT/'tracks.csv',index=False,float_format='%.15g')
    print(df.query("source=='HIP13402'")[['frame','scan','mid_hz','slope_hz_s','block']].round(4).to_string(index=False))
    print((df.mid_hz[:6].to_numpy()-df.mid_hz[6:].to_numpy()).round(2))
