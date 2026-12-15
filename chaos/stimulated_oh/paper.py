"""Recover published plot markers without any pixel picking or synthesized channels."""
import json
import re
import tarfile
import numpy as np
import requests
from scipy.optimize import curve_fit
from parkes import CACHE,ROOT,C,REST,digest,write

SRC="https://arxiv.org/src/astro-ph/0505231"
MEMBERS={"figure1.ps":"2c1a45c597c27697c882f7fdef635b1266c00b08e68ae64b98a69c03707c53e2",
         "figure3.ps":"42257414da8c08545691eab43c2e35969653a6e3f3a97c3dbcff8bc43a0d07de"}
# x ticks at -100,-50,0 km/s. y ticks on the left-hand linear power ratio axes.
AXES={"1720":([2046,4337,6629],[758,1750,2741,3733],[.98,1,1.02,1.04]),
      "repeat":([4878,5958,7038],[8260,8878,9495,10113],[.90,.95,1,1.05]),
      "1612":([4871,5950,7030],[5635,6253,6871,7488],[.90,.95,1,1.05])}


def source():
    p=CACHE/"wsrc"
    if not p.exists():
        p.parent.mkdir(exist_ok=True)
        r=requests.get(SRC,timeout=60)
        r.raise_for_status()
        p.write_bytes(r.content)
    return p


def calibrate(key,xy):
    xt,yt,val=AXES[key]
    v=np.polyval(np.polyfit(xt,[-100,-50,0],1),xy[:,0])
    ratio=np.polyval(np.polyfit(yt,val,1),xy[:,1])
    return v,ratio


def markers():
    path=source()
    figures=[]
    with tarfile.open(path) as a:
        for member,h in MEMBERS.items():
            raw=a.extractfile(member).read()
            assert digest(raw)==h
            pts=np.array(re.findall(rb"(\d+)\s+(\d+)\s+M1\b",raw),dtype=int)
            figures.append(np.split(pts,np.flatnonzero(np.diff(pts[:,0])>1000)+1))
    first,third=figures
    assert list(map(len,first))==[401]*3
    assert list(map(len,third))==[399,374,338,386]*2
    v,g=calibrate("1720",first[2])
    w,k=calibrate("repeat",third[4])
    result=dict(source=SRC,archive_sha256=digest(path.read_bytes()),members=MEMBERS,
                common_markers=len(w),max_kms_error=float(max(abs(v[1:-1]-w))),
                max_gain_error=float(max(abs(g[1:-1]-k))))
    data={}
    for name,pairs in zip(AXES,(first[2],third[4],third[5])):
        velocity,_=calibrate(name,pairs)
        data[name]=pairs[abs(velocity+45)<23].tolist()
    result["window_markers"]=data
    return result


def line(key,xy):
    v,y=calibrate(key,np.asarray(xy))
    v,y=v[::-1],y[::-1]
    near=abs(v+45)
    side=(near>=8)&(near<=20)
    fit=near<=5
    main=near<=4
    baseline=np.polyval(np.polyfit(v[side],y[side],1),v)
    z=y/baseline-1
    sign=1 if key=="1720" else -1
    def shape(x,a,centre,width):
        return a*np.exp(-4*np.log(2)*((x-centre)/width)**2)
    (strength,centre,width),_=curve_fit(shape,v[fit],sign*z[fit],p0=[.05,-45,2],
                                      bounds=([0,-48,.6],[.3,-42,5]))
    peak=np.flatnonzero(fit)[np.argmax(sign*z[fit])]
    freq=REST if sign==1 else 1612.23101
    dv=np.polyfit(np.arange(len(v)),v,1)[0]
    assert abs(dv*C**-1*freq*1.e6-4.e6/2048)<3
    return dict(line_mhz=key,step_kms=dv,raw_ratio=y[peak],peak_kms=v[peak],
                local_ratio=1+z[peak],fit_gain=1+sign*strength,fit_center_kms=centre,
                fit_fwhm_kms=width,fit_width_hz=width*freq*1.e6/C,baseline_std=np.std(z[side],ddof=2),
                area_kms=np.sum(z[main])*dv,area_hz=np.sum(z[main])*dv*freq*1.e6/C)


def sensitivity():
    g=np.exp(.05)
    sigma=.01*g
    v=np.arange(-15,16)*C*(4/2048)/REST
    x=np.exp(-np.log(2)*v**2)
    w=x/(x@x)
    # Hanning (1,2,1) smoothing of independent input noise, unit marginal variance.
    coeff=np.convolve(w,np.array([1.,2.,1.])/np.sqrt(6))
    result=[]
    for model,noise in [("single",sigma),("template",sigma*np.linalg.norm(coeff))]:
        for reference,multiplier in [("known",1),("second_5h",np.sqrt(2))]:
            for m in (.01,.05,.1,1.):
                result.append(dict(model=model,reference=reference,seed_change=m,gain=g,
                                   transmitted_change=m*g,extra_change=m*(g-1),
                                   noise=noise*multiplier,snr_extra=m*(g-1)/(noise*multiplier),
                                   seed_for_3sigma=3*noise*multiplier/(g-1)))
    return result


if __name__=="__main__":
    data=markers()
    (ROOT/"published.json").write_text(json.dumps(data,separators=(",",":"))+"\n",encoding="utf-8")
    main=[line(k,data["window_markers"][k]) for k in ("1720","1612")]
    write("published_response.csv",main)
    write("sensitivity.csv",sensitivity())
    print(data["max_kms_error"],data["max_gain_error"])
