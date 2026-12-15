"""Replay both measured controls and test clock gaps, masking and pilot arithmetic."""
import argparse
import hashlib
import json
import numpy as np
# Import this directory's orientation.py before acquire adds maser_gap to the path.
from orientation import check, PRE
from acquire import HERE, WINDOWS, extract, groups
from continuum import CUT, LENGTH, run, traces, evaluate, support, models, pump, midpoint, field


def first_attempt():
    # The first visit stopped at the known old header, before fetching any pilot visibilities.
    old = json.loads((HERE/"plan.json").read_text())
    new = json.loads((HERE/"calibration_plan.json").read_text())
    assert {k for k in old if old[k]!=new[k]}=={"acquire.py"}
    first = (HERE/"acquire.py").read_text().replace(
        '"plan.json","calibration_plan.json","polar.npz"', '"plan.json","polar.npz"').replace(
        'min(abs(g.header["GSTIA0"]-v) for v in (255.1164211391,256.1020660592))',
        'abs(g.header["GSTIA0"]-256.1020660592)').replace(
        'seal("calibration_plan.json",PLAN,True)', 'seal("plan.json",PLAN,True)')
    assert hashlib.sha256(first.encode()).hexdigest()==old["acquire.py"]


def receipts():
    records = {}
    files = []
    for key,(n,row,num,source,epoch) in WINDOWS.items():
        parts = json.loads((HERE/(key+"_ranges.json")).read_text())
        a = 46080+(row-1)*24620
        for item in parts[1:]:
            assert item["start"]==a
            a += item["length"]
        assert a==46080+(row-1+36*num)*24620
        for item in parts:
            if item["name"] in records:
                assert records[item["name"]]==item
            records[item["name"]] = item
        files.append((epoch,epoch+num*4))
    assert len(records)==39 and sum(r["length"] for r in records.values())==503568000
    for key,(row,_,epoch) in PRE.items():
        parts = json.loads((HERE/(key+"_ranges.json")).read_text())
        assert records["header1.bin"]==parts[0]
        a = 46080+(row-1)*24620
        for item in parts[1:]:
            assert item["name"] not in records and item["start"]==a
            records[item["name"]] = item
            a += item["length"]
        assert a==46080+(row-1+28*64)*24620
        files.append((epoch,epoch+64*4))
    assert len(records)==47 and sum(r["length"] for r in records.values())==591806080
    for url in {r["url"] for r in records.values()}:
        spans = sorted((r["start"],r["start"]+r["length"]) for r in records.values() if r["url"]==url)
        assert all(x[1]<=y[0] for x,y in zip(spans,spans[1:]))
    spans = sorted(files)
    assert all(x[1]<=y[0] for x,y in zip(spans,spans[1:]))
    assert WINDOWS["off_B"][4]-WINDOWS["off_A"][4]==6649
    assert CUT==1920 and WINDOWS["on_B"][4]-WINDOWS["on_A"][4]==CUT*4


def direct(d):
    product = d["products"]
    out = np.full(product.shape[:-1],complex(np.nan,np.nan))
    for k,j in zip(*np.where(d["valid"])):
        rr,ll,rl,_ = product[k,j].T
        out[k,j] = rl.conj()/np.sqrt(rr.real)/np.sqrt(ll.real)
    return out


def calibrated(d,mode):
    a = traces(d,mode)
    ref = np.nanmean(direct(d["polar"]),axis=0)
    zero = np.nanmean(direct(d["null"]),axis=0)
    rotation = (ref-zero).conj()/abs(ref-zero)
    expected = []
    for role, name in (("on","target"),("off","comp")):
        for i,k in zip("AB",(0,CUT)):
            x = direct(d[role+"_"+i])
            y = np.sum((x-(zero if mode else 0))*rotation,axis=-1).T/16
            np.testing.assert_allclose(y,a[name][:,k:k+128],atol=2e-14)
            if role=="off":
                expected.append(y)
        assert np.isnan(a[name][:,128:CUT]).all()
    comp = np.concatenate(expected,axis=1)
    floor = np.array([5*np.linalg.norm(v[np.isfinite(v)])/np.sqrt(2*np.isfinite(v).sum()) for v in comp])
    np.testing.assert_array_equal(a["mask"],a["valid"]&(abs(a["target"])>=floor[:,None]).all(axis=0))
    return a


def clock(q,mask):
    flags,values = evaluate(q,mask,CUT)
    assert flags["long"] is None
    changed = q.copy()
    changed[...,2::4] = np.nan
    altered = mask.copy()
    altered[2::4] = False
    blank,after = evaluate(changed,altered,CUT)
    assert blank["optional"] is None and blank["combined"] is None
    for name in ("displacement","basic","with_f","primary"):
        np.testing.assert_array_equal(flags[name],blank[name])
    for a,b in zip(values,after):
        for k,v in a.items():
            if k not in ("curvature","cancellation"):
                np.testing.assert_array_equal(v,b[k])


def geometry():
    # Independent Earth rotation and WGS84 geodesy using the installed historical IERS table.
    from astropy.coordinates import EarthLocation
    from astropy.time import Time
    from astropy.utils import iers
    site = EarthLocation.from_geocentric(3822625.9296,-154105.4893,5086486.1278,unit="m")
    sec = np.array([midpoint("polar"),PRE["early_on"][2]+126,midpoint("on_A"),midpoint("on_B")])
    t = Time(2453893.5,sec/86400,format="jd",scale="utc",location=site)
    with iers.conf.set_temp("auto_download",False):
        ha = np.deg2rad(t.sidereal_time("apparent").degree+157.21174)
    d = np.deg2rad(30.51103)
    a = np.arctan2(np.sin(ha)*np.cos(site.lat.rad),
                   np.sin(site.lat.rad)*np.cos(d)-np.cos(site.lat.rad)*np.sin(d)*np.cos(ha))
    b = np.array([field(s)[0] for s in sec])
    assert abs(np.rad2deg(2*((a-a[0])-(b-b[0])))).max()<.002


def verify(raw=False):
    first_attempt()
    receipts()
    d,checks = run(raw=raw)
    audit = check(raw=raw)
    assert [r["meets_criteria"] for r in audit]==[False,True]
    if raw:
        geometry()
    poison = dict(d)
    for s in ("on_A","on_B"):
        if raw:
            t,x = extract(s,False)
            x[2::4] = np.nan
            poison[s] = groups(t,x)
        else:
            p = {k:v.copy() for k,v in d[s].items()}
            p["products"][2::4] = np.nan
            p["valid"][2::4] = False
            poison[s] = p
    for mode in (True,False):
        a,b = calibrated(d,mode),traces(poison,mode)
        assert a["checks"]==b["checks"]
        for mask_key in ("mask","valid"):
            for name in ("target","comp"):
                z = a[name]
                use = a[mask_key] & np.isfinite(z).all(axis=0) & (abs(z)>0).all(axis=0)
                bad = b[mask_key] & np.isfinite(b[name]).all(axis=0) & (abs(b[name])>0).all(axis=0)
                for (groups_a,info),(groups_b,_) in zip(support(use,CUT),support(bad,CUT)):
                    for key in ("packets","lag1","lag2","lag31"):
                        np.testing.assert_array_equal(groups_a[key],groups_b[key])
                    assert info["packets"]<=32 and info["lag31"]<=1
                q = np.angle(z)
                clock(q,use)
                for _,x in models(LENGTH,3509):
                    clock(q+x,use)
                clock(q+pump()[:LENGTH],use)
    print("Verified both calibrators, omission of target slot 2, the 1,920-tick separation and the earlier sign test",
          "from 24,032 source and control rows" if raw else "offline")


if __name__=="__main__":
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--raw",action="store_true")
    verify(ap.parse_args().raw)
