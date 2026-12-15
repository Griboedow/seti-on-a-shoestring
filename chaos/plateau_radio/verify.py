"""Independently audit the measured data, controls and local and pooled sign counts."""
import json
import sys
import numpy as np
from study import BLOCKS,WIDTHS,D,packet,report
from capture import HERE,capture,pin,spec
from trains import pooled


def compare(x,y):
    if isinstance(y,dict):
        assert x.keys()==y.keys()
        for k in y:
            compare(x[k],y[k])
    elif isinstance(y,(bool,int)):
        assert x==y
    else:
        np.testing.assert_allclose(x,y,atol=2e-8,rtol=2e-9)


def independent(y,row):
    q=np.angle(y)
    q[...,2]=np.nan
    a,b,c=(q[...,i] for i in (0,1,3))
    r=2*a-3*b+c
    for name,direction,scale in (("local",-1,2),("doubler",1,4)):
        both=sum(int((np.sin(sign*direction*r+scale*D)>0).all(axis=0).sum()) for sign in (-1,1))
        assert both*16==row[name]["both"]
    for n in BLOCKS:
        blocks=q.reshape(2,-1,n,4)
        estimates=pooled(blocks)
        assert np.isfinite(estimates).all()
        # Independent estimate from two-sign thresholds on unmodulated disturbance.
        # This equality need not hold on an off-carrier control with phase slips.
        simple=sum(int((sign*estimates+D>0).all(axis=0).sum()) for sign in (-1,1))
        if n==64:
            print("64-packet joint hits beyond no-slip count",row["pooled"][str(n)]["both"]-16*simple)
        t=(np.arange(n)[:,None]*4+np.array([0,1,3])).ravel()
        mat=np.column_stack([np.ones(len(t)),t]+[(t>4*k).astype(float) for k in range(n)])
        # For each station, fit all steps and an intercept and slope by matrix inversion.
        sample=blocks[:,0,:,[0,1,3]].transpose(1,2,0).reshape(2,-1)
        slope=sample[:,1:2]-sample[:,:1]
        z=np.unwrap(sample-slope*t,axis=-1)
        coef=np.linalg.lstsq(mat,z.T,rcond=None)[0]
        np.testing.assert_allclose(coef[2:].T,estimates[:,0],atol=2e-9,rtol=1e-8)


def check():
    pin("figures")
    pin("results_lock")
    info=json.loads((HERE/"train_ranges.json").read_bytes())
    for item,expected in zip(info,spec(),strict=True):
        assert all(item[k]==v for k,v in expected.items())
        assert len(item["sha256"])==64
    d=report()
    compare(d,json.loads((HERE/"scores.json").read_bytes()))
    with np.load(HERE/"integrals.npz",allow_pickle=False) as b:
        for w in WIDTHS:
            independent(packet(b["clean"],w,5),d[str(w)])
    if "--raw" in sys.argv:
        capture(False)
    print("Verified 512 seconds, complementary signs, five widths, five pooling lengths and guard.")


if __name__=="__main__":
    check()
