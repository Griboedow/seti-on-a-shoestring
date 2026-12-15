"""Two matched-set tests, using one Bernoulli trial per usable stratum."""
import numpy as np
from service import *
from models import astro


def readall():
    raw={x["code"]:x for x in load("baseline.csv")}
    stars={x["code"]:x for x in load("stellar.csv")}
    counts={x["code"]:x for x in load("counts.csv")}
    solutions=load("solutions.csv")
    bycode=[]
    for link in load("matches.csv"):
        key=link["code"]
        src=stars.get(key,{})
        row=counts.get(key,{})
        sol=[r for r in solutions if r["code"]==key]
        astro_nss=any(astro(s) for s in sol)
        ruwe=num(src,"agis_ruwe")
        high=ruwe>=1.4
        anomaly=astro_nss or high
        A_valid=astro_nss or np.isfinite(ruwe)
        W_valid=num(row,"eligible")==1
        sites=[int(num(row,x,0)) for x in ["real","north","east","south","west"]]
        r=raw.get(key,{})
        bycode.append(dict(code=key,stratum=link["stratum"],role=link["role"],dr4=link["dr4"],
                           match=link["match"],ruwe3=r.get("ruwe"),ruwe4=src.get("agis_ruwe"),
                           ruwe_high=int(high),astro_nss=int(astro_nss),models="|".join(z["table"]+
                           "."+z["solution_type"] for z in sol if not z["table"].startswith("masses")),
                           A_usable=int(A_valid),A=int(anomaly) if A_valid else "",
                           W_usable=int(W_valid),W=int(sites[0]>0) if W_valid else "",
                           real=sites[0],inside_10k=row.get("inside_10k"),
                           shift_hits=sum(x>0 for x in sites[1:]),shift_neighbours=sum(sites[1:]),
                           tried=row.get("real_tried"),quality=row.get("real_quality"),
                           nearby_6=row.get("nearby"),multi_peak=src.get("agis_ipd_frac_multi_peak"),
                           blended=src.get("blended"),duplicate=src.get("agis_duplicated_source"),
                           num_components=src.get("agis_sea_num_components"),
                           sea_flag=src.get("agis_sea_env_flag")))
    return bycode


def compare(rows,name):
    out=[]
    dist=np.ones(1)
    for i in range(1,54):
        group="C%02d"%i
        relevant=[x for x in rows if x["stratum"]==group and x[name+"_usable"]]
        targets=[x for x in relevant if x["role"]=="target"]
        controls=[x for x in relevant if x["role"]=="control"]
        if not targets or len(controls)<2:
            continue
        nt=targets[0][name]
        nc=sum(x[name] for x in controls)
        p=(nt+nc)/(1+len(controls))
        dist=np.convolve(dist,np.array([1-p,p]))
        out.append(dict(code=group,endpoint=name,target=nt,controls=nc,n_controls=len(controls),p=p,
                        delta=nt-nc/len(controls)))
    k=sum(t["target"] for t in out)
    tail=dist[k:].sum()
    assert abs(dist.sum()-1)<1e-10
    print(name,len(out),k,sum(t["n_controls"] for t in out),sum(t["controls"] for t in out),
          np.mean([t["delta"] for t in out]),tail)
    result=dict(endpoint=name,n_targets=len(out),n_controls=sum(t["n_controls"] for t in out),
                target_hits=k,control_hits=sum(t["controls"] for t in out),
                equal_stratum_difference=np.mean([t["delta"] for t in out]),tail_p=tail,
                passes=int(len(out)>=30 and tail<=.025))
    return out,result


def main():
    rows=readall()
    save("indicators.csv",rows)
    strata,results=[],[]
    for name in ["W","A"]:
        detail,out=compare(rows,name)
        strata.extend(detail)
        results.append(out)
    save("tests.csv",results)
    save("strata.csv",strata)
    fgk=[r for r in rows if r["stratum"].startswith("C")]
    print("All FGK subsets")
    for role in ["target","control"]:
        group=[r for r in fgk if r["role"]==role]
        w=[r for r in group if r["W_usable"]]
        a=[r for r in group if r["A_usable"]]
        print(role,len(group),len(w),len(a))
        for keys,subset in [("W real shift_hits shift_neighbours inside_10k tried quality",w),
                            ("A astro_nss ruwe_high",a),("nearby_6",group)]:
            print({k:sum(num(r,k,0) for r in subset) for k in keys.split()})
    balance=[]
    old=load("baseline.csv")
    for field in ("phot_g_mean_mag","bp_rp","parallax","ruwe","teff_gspphot","b"):
        x,y=[],[]
        for i in range(1,54):
            block=[z for z in old if z["stratum"]=="C%02d"%i]
            q=[num(r,field) for r in block if r["role"]=="control"]
            if len(q)<2:
                continue
            x.append(num(block[0],field))
            y.append(np.mean(q))
        d=np.asarray(x)-np.asarray(y)
        balance.append(dict(field=field,n=len(x),median_target=np.median(x),median_control_mean=np.median(y),
                            mean_difference=np.mean(d),median_abs_difference=np.median(abs(d)),
                            max_abs_difference=np.max(abs(d))))
    save("balance.csv",balance)


if __name__=="__main__":
    main()
