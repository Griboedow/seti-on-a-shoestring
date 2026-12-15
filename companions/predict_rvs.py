"""Freeze signed radial components before reading the Gaia RVS epoch spectra."""
from orbit import *
CODES=("C23","C48","BH1","HD202410A")


def variants(code,t):
    """Velocities in km/s apart from one common offset and an undetermined node sign."""
    t=np.asarray(t)
    if code=="C48":
        fits=[r for r in load("c48_fits.csv") if r["mode"]=="colour" and r["agis"]=="1"]
        assert {r["mean"] for r in fits}=={"0","1"}
        for r in sorted(fits,key=lambda x:x["mean"]):
            B2=np.array([[num(r,"ec"),num(r,"nc")],[num(r,"es"),num(r,"ns")]])
            e,v=np.linalg.eigh(B2@B2.T)
            # Complete a circle with the missing line-of-sight coordinate.
            a=v[:,0]*np.sqrt(e[1]-e[0])
            if a[0]<0:
                a=-a
            rate=2*np.pi/num(r,"p")
            phase=rate*t
            yield ("mean" if r["mean"]=="1" else "median",
                   KMS*365.25*rate/num(r,"parallax")*(-a[0]*np.sin(phase)+a[1]*np.cos(phase)))
    else:
        r=next(r for r in load("solutions.csv") if r["code"]==code and r["table"]=="two_body_orbit")
        p=np.array([num(r,k) for k in PARAMS])
        _,_,K,unit=elements(p,t)
        yield "NSS",K*unit


def forecasts():
    stars={r["code"]:r for r in load("stellar.csv")}
    out=[]
    for code in CODES:
        sid=stars[code]["source_id"]
        with np.load(path(sid,"RV")) as z:
            order=np.argsort(z["obs_time_rv"])
            t=z["obs_time_rv"][order]-REF
            ids=z["transit_id"][order]
        assert np.isfinite(t).all()
        group=np.cumsum(np.r_[False,np.diff(t)>1.])
        split=int(.6*(1+group.max()))
        for mode,delta in variants(code,t):
            for i,(tid,day,g,dv) in enumerate(zip(ids,t,group,delta)):
                out.append(dict(code=code,source_id=sid,mode=mode,transit_id=tid,bjd_tcb=day+2455197.5+REF,
                                group=g,part="train" if g<split else "valid",gamma_catalogue=stars[code]["radial_velocity"],
                                dv_plus=dv,dv_minus=-dv))
    return out


if __name__=="__main__":
    save("rvs_forecasts.csv",forecasts())
