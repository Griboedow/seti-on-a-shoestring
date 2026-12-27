"""Measure what the combined catalog's flag gate excludes on the locked fits."""
from archive import np,pd,ID,read,save,locked
from select_stars import catalog


def audit():
    locked("forecast.sha256")
    locked("validation.sha256")
    pred=read("predictions.csv.gz")
    cat=catalog("merged")
    t=read("sample.csv")[[ID,"designation","stratum","var_flg","isolated"]].merge(
        cat[[ID,"designation","var_flg","sources","offset","cc_flags"]],how="left",on=ID,
        suffixes=("_4","_all"),validate="1:1")
    f=t.var_flg_all.fillna("")
    any_digit=f.str.contains("[0-9]")
    t["audit"]=np.select([t.designation_all.isna(),~any_digit,f.str.contains("[6-9]")],
                         ["unmatched","no_digits","kept"],default="missed")
    t["w1_audit"]=np.select([t.designation_all.isna(),~f.str[0].isin(list("0123456789")),
                              f.str[0].isin(list("6789"))],["unmatched","no_digits","kept"],default="missed")
    t["all_numeric"]=f.str.fullmatch("[0-9]{4}")
    save(t,"flags.csv")
    fits=pred.merge(t,on=[ID,"stratum","isolated"],validate="m:1")
    rows=[]
    for (s,m,k),q in fits.groupby(["stratum","subset","k"]):
        for level,p in [("all",q),("repeat",q[q.repeat]),("survives",q[q.survives])]:
            u=p.audit
            rows.append(dict(stratum=s,subset=m,k=k,level=level,n=len(p),
                             unmatched=(u=="unmatched").sum(),no_digits=(u=="no_digits").sum(),
                             kept=(u=="kept").sum(),missed=(u=="missed").sum(),
                             missed_all_digits=((u=="missed")&p.all_numeric).sum(),
                             w1_missed=(p.w1_audit=="missed").sum(),w1_kept=(p.w1_audit=="kept").sum()))
    result=pd.DataFrame(rows)
    save(result,"audit.csv")
    power=read("trials.csv.gz").merge(t[[ID,"audit"]],on=ID,validate="m:1")
    power=power.groupby(["stratum","subset","k","audit","trial"],as_index=False)[
        ["count","passed"]].sum()
    save(power,"flag_power.csv")
    print(result[(result.subset=="full")&(result.level=="repeat")].to_string(index=False))
    print("All-strata outside-eclipse survivors",fits.survives.sum())


if __name__=="__main__":
    audit()
