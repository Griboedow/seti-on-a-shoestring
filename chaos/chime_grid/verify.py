"""Audit the raw-data conventions, exposure, transfer gates and measured tables."""
import json
import subprocess
import sys
import numpy as np
from audit import HERE, pin
from reduction import data, stokes, common, N


def synthetic():
    a = np.ones((5,2,4043),complex)
    a[0,:,:4]=np.nan
    a[1,:,4039:]=np.nan
    a[2,:,17]=np.nan
    a[3,1]=np.nan
    take,lo,hi,counts=common(a,np.array([1,1,1,1,0],bool),np.array([3,-2,1,5,0]),2)
    assert (lo,hi)==(9,4035) and list(take)==[0,1] and counts==dict(empty=1,interrupted=1)
    rng=np.random.default_rng(349)
    psi=rng.uniform(-np.pi,np.pi,size=513)
    phi=rng.uniform(-np.pi,np.pi,size=513)
    f=643.5
    attr=dict(lag_s=-1.3e-9,lag_phi=26.,rm_qu=32.,psi0_qu=8.)
    beta=psi+attr["rm_qu"]*(299792458/(f*1e6))**2+np.deg2rad(8)
    x=np.cos(beta)*np.exp(1j*phi)
    y=np.sin(beta)*np.exp(1j*(phi-2*np.pi*attr["lag_s"]*f*1e6-np.deg2rad(26)))
    i,p=stokes((x,y),f,attr)
    np.testing.assert_allclose(i,1,atol=1e-12)
    np.testing.assert_allclose(p,np.exp(2j*psi),atol=1e-12)


def direct(name,x,off,cut,notes,sky,three):
    spec=notes[name]
    assert spec["on"][1]-spec["on"][0]==spec["blank"][1]-spec["blank"][0]==N
    assert spec["blank"][1]<=spec["on"][0]
    assert spec["good"]==sum(spec["used"])+spec.get("omitted",0)
    assert bool(spec.get("secondary")) == (name=="FRB20190423A")
    assert len(spec["power_checks"])==8 and spec["edge_delay_ms"] < spec["on_margin_ms"]
    assert all(v["archived_dm"][2]>.999 for v in spec["power_checks"])
    np.testing.assert_allclose(off.mean(axis=1),0,atol=1e-9)
    q=np.angle(x)
    snr=(abs(x)/np.sqrt((off.real**2+off.imag**2).sum(axis=1)[:,None]/(2*N))).min(axis=0)
    weight=(snr>=5)*np.minimum(snr/20,1)**2
    triple=np.lib.stride_tricks.sliding_window_view(weight,3).min(axis=1)
    expect=np.flatnonzero(triple.cumsum()>=.4*triple.sum())[0]+3
    assert cut==expect
    for m in range(2,17):
        actual=sky[name]["sky"][m-2]
        for j,s in enumerate((slice(None,cut),slice(cut,None))):
            a=m*q[:,s]
            w=weight[s]
            mu=np.minimum(w[:-1],w[1:])
            v=np.minimum(mu[:-1],mu[1:])
            one=np.average(np.exp(1j*(2*a[:,:-1]-a[:,1:])),weights=mu,axis=1)
            two=np.average(np.exp(1j*(4*a[:,:-2]-a[:,2:])),weights=v,axis=1)
            if j==0:
                u=one.conj()/abs(one)
            for key,score in (("one",one*u),("two",two*u**3)):
                np.testing.assert_allclose(actual[key+"_"+str(j)],score.real.min(),atol=1e-10)
    for label,region in [("early",range(0,cut-3,4)),("late",range(4*((cut+3)//4),N-3,4))]:
        good=[i for i in region if min(snr[i],snr[i+1],snr[i+3])>=5]
        part=three[name][label]
        assert len(good)==part["retained"] and len(region)==part["available"]
        z=x/abs(x)
        r=z[:,good]**2*z[:,np.array(good)+1].conj()**3*z[:,np.array(good)+3]
        for arm,base,response in [("doubler",r,np.pi/8),("passive",r.conj(),np.pi/16)]:
            yes=sum(int((((base*np.exp(1j*s*response)).imag>=0)==(s==1)).all(axis=0).sum())
                    for s in (-1,1))
            assert part["primary"][arm]["correct"]==yes


if __name__=="__main__":
    for key in ("plan","reducer","additional","partial_plan","before_angles","result_lock","figures"):
        pin(key)
    synthetic()
    files=[json.loads((HERE/(key+".json")).read_bytes()) for key in ("masks","sky","three")]
    for visit in data():
        direct(*visit,*files)
    for app in ("search.py","bridge.py"):
        subprocess.run([sys.executable,"-B",str(HERE/app)],check=True)
    if "--raw" in sys.argv:
        subprocess.run([sys.executable,"-B",str(HERE/"partial.py")],check=True)
    print("Verified three CHIME reductions, exposure, phase tests and replay tables.")
