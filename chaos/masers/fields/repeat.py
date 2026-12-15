"""Use the original frequency selector, phase rule, controls and thresholds."""
import json
import sys
import numpy as np
from intake import HERE,FIELDS,STAGES,N,load,samples,sha,write,read
import bands
from voltage import LINES,FS
from rules import settings,best,coherence
from search import evaluate,locked as original

FILES=("plan.md","intake.py","repeat.py","files.csv","A_ranges.csv","A_grid.csv",
       "A_lines.csv","forecast.json","../lock.json")


def hashes():
    return {f:sha((HERE/f).read_bytes().replace(b"\r\n",b"\n")) for f in FILES}


def locked():
    original()
    assert hashes()==json.loads((HERE/"lock.json").read_text())
    return json.loads((HERE/"forecast.json").read_text())


def correction(field,stage):
    from astropy.coordinates import SkyCoord,EarthLocation,LSRK
    from astropy.time import Time
    import astropy.units as u
    from astropy.utils import iers
    iers.conf.auto_download=False
    ra,dec,v,t,_=FIELDS[field]
    stamp=Time(58060+(t+(1280*N/FS if stage!="A" else 0))/86400,format="mjd")
    obs=EarthLocation.from_geodetic(-79.83984,38.43313,824)
    coord=SkyCoord(ra*u.deg,dec*u.deg)
    stationary=SkyCoord(coord.ra,coord.dec,distance=1*u.kpc,pm_ra_cosdec=0*u.mas/u.yr,
                        pm_dec=0*u.mas/u.yr,radial_velocity=0*u.km/u.s)
    return (stationary.transform_to(LSRK()).radial_velocity+
            coord.radial_velocity_correction(obstime=stamp,location=obs)).to_value("km/s")


def build(field,stage,bank=None):
    v=FIELDS[field][2]
    cor=correction(field,stage)
    # Adapt input metadata only. The frozen selector uses 45+cor for a -45 km/s source.
    # OFF is evaluated using B's on-source frequency, with no sky correction for the offset.
    raw,lines=bands.samples,bands.LINES
    bands.samples=lambda _,node,ch:samples(field,stage,node,ch)
    bands.LINES={**LINES,"1665":(3,8,LINES["1665"][2])}
    rows,data=[],{}
    try:
        for line in LINES:
            row,z=bands.tune(stage,line,cor-v-45,None if bank is None else bank[line])
            row.update(lsrk_kms=cor,velocity_kms=row["velocity_kms"]+45+v)
            rows.append(dict(field=field,**row))
            data[line]=z
    finally:
        bands.samples,bands.LINES=raw,lines
    return rows,data


def fit():
    original()
    lines,grid,bank=[],[],{}
    for field in FIELDS:
        obs,data=build(field,"A")
        lines.extend(obs)
        bank[field]={}
        for r in obs:
            line=r["line"]
            options=settings(data[line])
            grid.extend(dict(field=field,line=line,**v) for v in options)
            bank[field][line]=dict(offset=r["offset"],ratio=r["ratio"],**best(options))
    if (HERE/"lock.json").exists():
        old=locked()
        for field in FIELDS:
            for line in LINES:
                for k,v in bank[field][line].items():
                    np.testing.assert_allclose(v,old[field][line][k],atol=.01 if k=="offset" else 1.e-6)
        return
    write(HERE/"A_lines.csv",lines)
    write(HERE/"A_grid.csv",grid)
    (HERE/"forecast.json").write_bytes((json.dumps(bank,indent=2)+"\n").encode())
    (HERE/"lock.json").write_bytes((json.dumps(hashes(),indent=2)+"\n").encode())


def score(bank):
    results,refs,lines,coh=[],[],[],[]
    for field,f in bank.items():
        obs,data=build(field,"B",f)
        null,activity,tests=evaluate(obs,data,f)
        refs.extend(dict(field=field,**r) for r in null)
        coh.extend(dict(field=field,**r) for r in activity)
        off,background=build(field,"OFF",f)
        lines.extend(obs+off)
        for t,r in zip(tests,off,strict=True):
            line=t["line"]
            assert line==r["line"]
            scan=background[line]
            coh.extend(dict(field=field,**a) for a in coherence("OFF",line,scan))
            ctrl,=settings(scan,f[line])
            results.append(dict(field=field,**t,off_ratio=r["ratio"],off_score=ctrl["score"],
                                off_margin=ctrl["margin"]))
    return {"B_OFF_lines":lines,"results":results,"coherence":coh,"surrogates":refs}


if __name__=="__main__":
    if sys.argv[1]=="train":
        load("A")
        fit()
    else:
        bank=locked()
        for s in ("B","OFF"):
            load(s)
        for name,rows in score(bank).items():
            write(HERE/(name+".csv"),rows)
