"""Check the differential-power geometry, support and independent amplitude summaries."""
import subprocess
import sys
import json
import numpy as np
from reconstruct import HERE,pin,RM,project,measure
sys.path.append(str(HERE.parent/"chime_grid"))
from audit import same


def check_projection():
    freq=800-.390625*np.arange(1024)
    for f in (freq[::2],freq[1::2]):
        psi=np.linspace(-.9,1.3,103)
        faraday=RM*(299792458/(f[:,None]*1e6))**2
        x=np.cos(psi+faraday)
        y=np.sin(psi+faraday)*np.exp(1j*2*np.pi*f[:,None]*.00325)
        diff=abs(x)**2-abs(y)**2+.12
        h=project(f,RM)[1]@diff
        np.testing.assert_allclose(h[0]+1j*h[1],np.exp(2j*psi),atol=1e-12)
        np.testing.assert_allclose(h[2],.12,atol=1e-12)
        g=project(f,-RM)[1]@diff
        np.testing.assert_allclose(g[0]+1j*g[1],np.exp(-2j*psi),atol=1e-12)


def check_data():
    d=json.loads((HERE/"reconstruction.json").read_bytes())
    with np.load(HERE/"profiles.npz",allow_pickle=False) as b:
        np.testing.assert_array_equal(np.flatnonzero(b["reason"]==0),b["ids"])
        assert (b["reason"]==3).sum()==d["no_variance"]==279
        assert np.isfinite(b["context"]).all()
        assert len(b["ids"])==d["n"]==745
        for n in (8,4,1):
            same(measure(b,n),d["readout"][str(n)])
        r=d["readout"]["8"]
        y,u=b["primary"].reshape(2,2,192,8).sum(axis=-1)
        keep=(abs(y)**2>=12.5*(abs(u)**2).mean(axis=-1,keepdims=True)).all(axis=0)
        runs=np.split(np.flatnonzero(keep),np.flatnonzero(np.diff(np.flatnonzero(keep))!=1)+1)
        t=max(runs,key=len)
        assert [int(t[0]),int(t[-1])+1,len(t)]==[r["lo"],r["hi"],r["length"]]
        z=y[:,t]
        vel=np.angle(z[:,1:]*z[:,:-1].conj())
        track=np.pad(vel.cumsum(axis=-1),((0,0),(1,0)))
        np.testing.assert_allclose(np.ptp(track,axis=1)*90/np.pi,r["primary"]["span"])
        np.testing.assert_allclose(abs(np.exp(1j*(track[0]-track[1])).mean()),
                                   r["primary"]["agreement"])
        assert r["swing_ok"] and r["snr_ratio"]>=2


if __name__=="__main__":
    for key in ("design","runner","result_lock","figures"):
        pin(key)
    check_projection()
    check_data()
    if "--raw" in sys.argv:
        subprocess.run([sys.executable,"-B",str(HERE/"replay.py")],check=True)
    print("Verified differential-power reconstruction and 102 consecutive measurements.")
