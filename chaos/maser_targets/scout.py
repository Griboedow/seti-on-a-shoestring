"""Spectral search on the small first excerpt only. Never read a held-out block."""
import json
import sys
import numpy as np
from scipy.fft import fft,fftfreq,fftshift
from source import HERE,FS,FFT,STEPS,FIELDS,CHANNELS,SETS,read,sha,write,voltage,selection,load

REST={"1612":1612.23101,"1665":1665.40184,"1667":1667.35903,"1720":1720.52998,
      "6668":6668.519}
DF=FS/FFT
FREQ=fftshift(fftfreq(FFT,1/FS))
GAP=4*FFT//STEPS


def geometry():
    from astropy.coordinates import SkyCoord,EarthLocation,LSRK
    from astropy.time import Time
    import astropy.units as u
    from astropy.utils import iers
    iers.conf.auto_download=False
    site=EarthLocation.from_geodetic(-79.83984,38.43313,824)
    rows=read("files.csv")
    out=[]
    for group,(on,ref) in FIELDS.items():
        a,b=[next(x for x in rows if x["target"]==label) for label in (on,ref)]
        centre,other=[SkyCoord(float(x["ra"])*u.deg,float(x["dec"])*u.deg) for x in (a,b)]
        # For the off-axis candidate use the catalogued peak position for the Doppler correction.
        location=centre if group=="OH" else SkyCoord("19h01m18.7154s +04d39m34.345s")
        time=Time(int(a["mjd"])+int(a["seconds"])/86400,format="mjd")
        star=SkyCoord(location.ra,location.dec,distance=1*u.kpc,pm_ra_cosdec=0*u.mas/u.yr,
                      pm_dec=0*u.mas/u.yr,radial_velocity=0*u.km/u.s)
        cor=star.transform_to(LSRK()).radial_velocity
        cor+=location.radial_velocity_correction(obstime=time,location=site)
        velocity=-45. if group=="OH" else 81.
        out.append(dict(group=group,on=on,comparison=ref,separation_deg=centre.separation(other).deg,
                        field_offset_arcmin=centre.separation(location).arcmin,
                        source_ra=location.ra.deg,source_dec=location.dec.deg,
                        seconds_apart=int(b["seconds"])-int(a["seconds"]),
                        correction_kms=cor.to_value("km/s"),vlsr=velocity))
    return out


def spectrum(x):
    y=x[:,:x.shape[1]//FFT*FFT].reshape(-1,FFT,2)
    power=abs(fft(y,axis=1))**2/FFT**2
    avg=power.mean(axis=0,dtype=np.float64).sum(axis=-1)
    return np.convolve(fftshift(avg),np.ones(11)/11,mode="same")


def guards(i):
    delta=np.array([-GAP,GAP])
    if i-GAP<12:
        delta=np.array([GAP,2*GAP])
    elif i+GAP>=FFT-12:
        delta=np.array([-GAP,-2*GAP])
    return np.array([i,*(i+delta)])


def metrics(s,i):
    a,b,c=s[guards(i)]
    return dict(power=float(a),ref1=float(b),ref2=float(c),contrast=float(2*a/(b+c)))


def measurement(z,i):
    a,b=[metrics(y,i) for y in z]
    return dict(**a,**{"other_"+k:v for k,v in b.items()},relative=a["contrast"]/b["contrast"])


def accepted(r):
    return r["contrast"]>=1.5 and r["relative"]>=1.3


def probe(geom):
    rows=[]
    cache={}
    for info in geom:
        group=info["group"]
        oh=group=="OH"
        for label,rest in REST.items():
            if oh!=(label!="6668"):
                continue
            node=(2 if label=="1720" else 3) if oh else 4
            base={2:1875.,3:1687.5,4:6750.}[node]*1e6
            expected=rest*1e6*(1+(info["correction_kms"]-info["vlsr"])/299792.458)
            for phase in ((0.,.5) if oh else (0.,)):
                ch=round((base-expected)/FS-phase)
                assert ch in CHANNELS[node]
                rf=base-(ch+phase)*FS
                if (node,ch) not in cache:
                    cache[node,ch]=[spectrum(voltage("early",target,node,ch)) for target in FIELDS[group]]
                spectra=cache[node,ch]
                for sign in ((-1,1) if oh else (-1,)):
                    match=(np.abs(rf+sign*FREQ-expected)<=(25000 if oh else 75000))
                    match&=(abs(FREQ)>2000)&(abs(FREQ)<FS/2-2000)
                    assert match.any()
                    ix=max(np.flatnonzero(match),key=lambda j:metrics(spectra[0],j)["contrast"])
                    sky=rf+sign*FREQ[ix]
                    out=measurement(spectra,ix)
                    rows.append(dict(group=group,line=label,node=node,channel=ch,half=phase,sign=sign,
                                     predicted_mhz=expected/1.e6,sky_mhz=sky/1.e6,
                                     vlsr=info["correction_kms"]+(1-sky/(rest*1e6))*299792.458,
                                     index=int(ix),mixer_hz=float(FREQ[ix]),
                                     guard1_hz=float(FREQ[guards(ix)[1]]),guard2_hz=float(FREQ[guards(ix)[2]]),
                                     **out,early_ok=int(accepted(out))))
    return rows


def select(rows):
    votes={}
    for r in rows:
        if r["group"]=="OH":
            key=(r["half"],r["sign"])
            votes[key]=votes.get(key,0.)+np.log(float(r["relative"]))
    best=max(votes,key=votes.get)
    return [r for r in rows if r["group"]!="OH" or (r["half"],r["sign"])==best]


def hashes():
    return {f:sha((HERE/f).read_bytes().replace(b"\r\n",b"\n")) for f in
            ("selection_lock.json","scout.py","early_ranges.csv","geometry.csv","acquisition.csv","forecast.json")}


def locked():
    selection()
    if hashes()!=json.loads((HERE/"lock.json").read_text()):
        raise RuntimeError("Acquisition has changed")
    return json.loads((HERE/"forecast.json").read_text())


def train():
    selection()
    geo=geometry()
    rows=probe(geo)
    bank=select(rows)
    if (HERE/"lock.json").exists():
        assert [x["index"] for x in bank]==[x["index"] for x in locked()]
        return
    write("geometry.csv",geo)
    write("acquisition.csv",rows)
    (HERE/"forecast.json").write_bytes((json.dumps(bank,indent=2)+"\n").encode())
    (HERE/"lock.json").write_bytes((json.dumps(hashes(),indent=2)+"\n").encode())


def averaged(x,f):
    w=np.exp(-2j*np.pi*f*np.arange(STEPS)/FS)
    y=np.einsum("btjp,j->pbt",x.reshape(len(x),-1,STEPS,2),w)/STEPS
    y*=np.exp((-2j*np.pi*STEPS/FS)*f*np.arange(y.shape[-1]))
    return y


def coherence(y):
    val=[]
    for k in range(1,33):
        a,b=y[:,:-k],y[:,k:]
        val.append(float(abs(np.mean(b*a.conj()))/np.sqrt(np.mean(abs(a)**2)*np.mean(abs(b)**2))))
    return val


def confirm(bank):
    results,curves=[],[]
    for f in bank:
        on,other=[voltage("check",t,f["node"],f["channel"]) for t in FIELDS[f["group"]]]
        metrics_b=measurement([spectrum(x) for x in (on,other)],f["index"])
        item=dict(line=f["line"],**metrics_b,usable=int(bool(f["early_ok"]) and accepted(metrics_b)))
        for name,x,hz in [("on",on,"mixer_hz"),("other",other,"mixer_hz"),
                          ("side1",on,"guard1_hz"),("side2",on,"guard2_hz")]:
            for p,y in enumerate(averaged(x,f[hz])):
                r=coherence(y)
                item[f"{name}_{p}"]=r[0]
                if name=="on":
                    half=next((k for k,u in enumerate(r,1) if u<r[0]/2),None)
                    item[f"half_us_{p}"]=("" if r[0]<=.1 else ">2796" if half is None else half*STEPS/FS*1e6)
                curves.extend(dict(line=f["line"],band=name,pol=p,lag=k,us=k*STEPS/FS*1e6,
                                   terms=len(y)*(y.shape[-1]-k),correlation=c) for k,c in enumerate(r,1))
        results.append(item)
    return results,curves


if __name__=="__main__":
    if sys.argv[1]=="train":
        train()
    elif sys.argv[1]=="check":
        bank=locked()
        load("check")
        results,curves=confirm(bank)
        write("results.csv",results)
        write("coherence.csv",curves)
