"""OH line acquisition and complex base-step averages. Never retune in B."""
import numpy as np
from scipy.fft import fft, fftfreq
from voltage import BASE, FFT, FS, BLOCKS, LINES, START, centre, samples

GUARDS = np.array([0.,-4.,4.])*FS/BASE


def correction(stage):
    """Approximate conventional LSRK correction in km/s at the file start."""
    from astropy.coordinates import SkyCoord,EarthLocation,LSRK
    from astropy.time import Time
    import astropy.units as u
    from astropy.utils import iers
    iers.conf.auto_download = False
    obs = EarthLocation.from_geodetic(-79.83984,38.43313,824)
    t = Time(58110+START[stage]/86400,format="mjd")
    coord = SkyCoord(36.7668*u.deg,61.8723*u.deg)
    stationary = SkyCoord(coord.ra,coord.dec,distance=1*u.kpc,pm_ra_cosdec=0*u.mas/u.yr,
                          pm_dec=0*u.mas/u.yr,radial_velocity=0*u.km/u.s)
    solar = stationary.transform_to(LSRK()).radial_velocity.to_value("km/s")
    return solar+coord.radial_velocity_correction(obstime=t,location=obs).to_value("km/s")


def integrate(raw, freq):
    """Output axes are polarization, band, block and step. Rephase each block."""
    weights = np.exp((-2j*np.pi/FS)*(freq+GUARDS[:,None])*np.arange(BASE))/BASE
    y = np.einsum("btjp,fj->pfbt",raw.reshape(len(BLOCKS),-1,BASE,2),weights,optimize=False)
    y *= np.exp((-2j*np.pi*BASE/FS)*freq*np.arange(y.shape[-1]))
    return y


def tune(stage,line,cor,forecast=None):
    node,ch,rest = LINES[line]
    raw = samples(stage,node,ch)
    sky = rest*1e6*(1+(45+cor)/299792.458)
    expected = centre(node,ch)-sky
    assert abs(expected)+30000+max(GUARDS) < FS/2
    freq = fftfreq(FFT,1/FS)
    spec = np.abs(fft(raw.reshape(-1,FFT,2),axis=1))**2
    avg = spec.mean(axis=0,dtype=np.float64).sum(axis=-1)
    smooth = np.convolve(avg,np.ones(11)/11,mode="same")
    if stage == "A":
        ix = np.where(np.abs(freq-expected)<=30000,smooth,-1.).argmax()
        offset = freq[ix]-expected
    else:
        offset = forecast["offset"]
    peak = expected+offset
    ii = [np.argmin(np.abs(freq-(peak+x))) for x in GUARDS]
    ratio = smooth[ii[0]]/np.mean(smooth[ii[1:]])
    row = dict(stage=stage,line=line,rest_mhz=rest,lsrk_kms=cor,expected_hz=expected,
               offset=offset,mixer_hz=peak,sky_mhz=(centre(node,ch)-peak)/1e6,
               velocity_kms=-45+299792.458*offset/(rest*1e6),ratio=ratio,
               lower_fft=float(smooth[ii[1]]),main_fft=float(smooth[ii[0]]),upper_fft=float(smooth[ii[2]]))
    return row,integrate(raw,peak)


def build(stage,forecasts=None):
    cor = correction(stage)
    rows, data = [], {}
    for line in LINES:
        row,z = tune(stage,line,cor,None if forecasts is None else forecasts[line])
        rows.append(row)
        data[line] = z
    return rows, data
