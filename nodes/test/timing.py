"""Check later transits only once every frozen photometric result is on disk."""
import gzip
import json
import numpy as np
import pandas as pd
from scipy.optimize import brentq
from orbit import HERE,NODES,DIRS,CAT,digest,lock,Trajectory,survey,write


def scored():
    ledger = json.loads((HERE/"scores.json").read_text())
    for name,value in lock().items():
        assert value==ledger[name],name
    for name,value in ledger["results"].items():
        assert digest(HERE/name)==value,name
    d = pd.read_csv(HERE/"decisions.csv")
    assert set(d.kic)==set(DIRS) and len(d)==4
    q = pd.read_csv(HERE/"quarters.csv").query('split=="late"')
    assert set(q.kic)==set(DIRS) and q.quarter.between(9,17).all()
    return q


def extract(quarters):
    # No measured late times enter any proposed observing window or score.
    table = NODES.parent/"timing"/"table3.tsv.gz"
    info = {}
    for kic,p in DIRS.items():
        q = quarters[quarters.kic==kic]
        dates = [(z.quarter,z.first_bkjd,z.last_bkjd) for z in q.itertuples()]
        for k in (p.src,p.dst):
            info[("%.2f"%float(k[1:])).encode()] = (kic,k,dates)
    if not table.exists():
        return pd.read_csv(HERE/"later_times.csv").iloc[:,:9]
    out = []
    with gzip.open(table,"rb") as f:
        for record in f:
            if record.startswith(b"#"):
                continue
            koi,_,rest = record.partition(b"\t")
            if koi.strip() not in info:
                continue
            host,k,intervals = info[koi.strip()]
            number,_,rest = rest.partition(b"\t")
            t,_,extra = rest.partition(b"\t")
            expected = float(t)+67.
            zone = [(q,a,b) for q,a,b in intervals if a<=expected<=b]
            if not zone:
                continue
            assert len(zone)==1
            q,start,end = zone[0]
            dt,sig,flag,over = extra.split(b"\t")[:4]
            actual = expected+float(dt)/1440.
            if start<=actual<=end:
                out.append(dict(kic=host,koi=k,quarter=q,number=int(number),expected=expected,
                               measured=actual,error_min=float(sig),out=int(flag),over=int(over)))
    return pd.DataFrame(out).sort_values(["kic","koi","expected"]).reset_index(drop=True)


def minimum(src,k,t):
    def slope(tt):
        p = src.xyz(k,tt)
        return p[1]*p[4]+p[2]*p[5]
    margin = min(.8,.10*CAT.loc[k].koi_period)
    mid = brentq(slope,t-margin,t+margin,xtol=1.e-10)
    r = src.xyz(k,mid)
    assert r[0]>0
    return mid,np.hypot(*r[1:3])


def main():
    q = scored()
    data = extract(q)
    data["accepted"] = (data.out==0)&(data.over==0)&data.error_min.between(0.,30.,inclusive="right")
    rows = []
    for kic,row in DIRS.items():
        model = Trajectory(kic,True)
        for k in (row.src,row.dst):
            p = CAT.loc[k]
            ix = (data.koi==k)&data.accepted
            t = data.loc[ix,"expected"].to_numpy()
            catalog = p.koi_time0bk+np.rint((t-p.koi_time0bk)/p.koi_period)*p.koi_period
            times,chords = np.array([minimum(model,k,x) for x in catalog]).T
            actual = data.loc[ix,"measured"].to_numpy()
            resid = 1440.*(actual-times)
            reference = 1440.*(actual-catalog)
            uncertainty = data.loc[ix,"error_min"].to_numpy()
            # Margin between masked region and an exposure touching either
            # end of a nominal-duration transit centered at the measured time.
            margin = p.koi_duration*30.+survey.CADENCE*720.-abs(reference)
            for col,val in [("catalog",catalog),("dynamical",times),("dynamical_b",chords),
                           ("model_offset_min",resid),("catalog_offset_min",reference),
                           ("mask_margin_min",margin)]:
                data.loc[ix,col] = val
            rows.append(dict(kic=kic,koi=k,name=p.kepler_name,source=k==row.src,n=len(times),
                 median_error_min=np.median(uncertainty),median_model_offset_min=np.median(resid),
                 median_abs_model_min=np.median(abs(resid)),p90_abs_model_min=np.quantile(abs(resid),.90),
                 worst_abs_model_min=np.max(abs(resid)),median_abs_catalog_min=np.median(abs(reference)),
                 beyond_3sigma=int((abs(resid)>3*uncertainty).sum()),min_mask_margin_min=np.min(margin)))
    write(data,"later_times.csv")
    write(pd.DataFrame(rows),"clock_accuracy.csv")
    print(pd.DataFrame(rows).round(2).to_string(index=False))


if __name__=="__main__":
    main()
