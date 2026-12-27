"""Simultaneous shift trials with unchanged cadence masks and pointing basis."""
from fetch import HERE, TARGET, pd, np


def summarize(label, ids, column, placements, mean=False):
    a=placements[placements.epic.isin(ids)]
    signal=a.pivot(index="shift",columns="epic",values=column)
    power=a.pivot(index="shift",columns="epic",values="power")
    stack=signal.loc[power.min(axis=1)>=.5].to_numpy()
    assert np.isfinite(stack).all() and len(stack)>100
    agg=np.mean if mean else np.median
    n=len(ids)
    score=agg(stack,axis=1)
    if n==1:
        leave=score
    else:
        leave=np.min([agg(np.delete(stack,j,1),axis=1) for j in range(n)],axis=0)
    # Loss coefficients increase by exactly the injected amplitude after projection.
    # Require a positive majority and a positive result on every deletion.
    def flags(x):
        values=score[1:]+x
        rank=(1+(score[None,1:]>=values[:,None]).sum(axis=1))/len(score)
        signs=((stack[1:]+x)>0).sum(axis=1)>n/2
        return int(np.sum((rank<=.01)&signs&(leave[1:]+x>0)))
    counts=[flags(k) for k in (0,.5,1,-1)]
    ns=len(score)-1
    sensitive=counts[2]>=ns*.8 and max(counts[0],counts[3])<=ns*.05
    upper=sum(score>=score[0])
    positive=(stack[0]>0).sum()
    shared=upper<=.01*len(score) and positive>n/2 and leave[0]>0
    q05,q95=np.quantile(score[1:],[.05,.95])
    supported=(n>=2 if mean else n>=8)
    return dict(test=label,stars=n,estimate=score[0],positive=positive,min_omit=leave[0],
                upper=upper,lower=sum(score<=score[0]),shifts=ns,
                sign_pass=shared,supported=supported,sensitive=sensitive,
                null=counts[0],half=counts[1],unit=counts[2],reverse=counts[3],
                shift05=q05,shift95=q95,unit05=q05+1,
                disfavors_unit=supported and sensitive and score[0]<q05+1,
                shift_upper_scale=score[0]-q05),pd.DataFrame(
                dict(test=label,shift=signal.index[power.min(axis=1)>=.5],scale=score))


def main():
    a=pd.read_csv(HERE/"placements.csv.gz")
    meta=pd.read_csv(HERE/"stars.csv").query("eligible")
    catalog=pd.read_csv(HERE/"geometry.csv")
    bright=meta.merge(catalog,on="epic").query("8.5<=kp<=10.5 and epic!=@TARGET and not prior")
    flat=bright[bright.flat>.80]
    assert len(bright)==22 and len(set(bright.column))==22
    # The column recorded for 249673118 is a strict subset of 249673195.
    groups=[("target_total",[TARGET],"all",False),("target_column",[TARGET],"column",False),
            ("target_shape",[TARGET],"shape",False),
            ("physical",[249673195,249645244],"physical",True),
            ("published_neighbor",[249704360],"physical",True)]
    for label,stars in [("bright",bright),("flat",flat)]:
        for column in ["column","shape","all"]:
            groups.append((label+"_"+column,stars.epic.tolist(),column,False))
    rows,dist=[],[]
    for label,ids,key,use_mean in groups:
        record,trial=summarize(label,ids,key,a,use_mean)
        rows.append(record)
        dist.append(trial)
    results=pd.DataFrame(rows)
    print(results.round(4).to_string(index=False))
    results.to_csv(HERE/"results.csv",index=False,float_format="%.10g")
    pd.concat(dist).to_csv(HERE/"shifts.csv.gz",index=False,float_format="%.10g",
                           compression={"method":"gzip","mtime":0})
    s=a[a["shift"]==0].merge(catalog[["epic","kp","prior"]],on="epic")
    s[["epic","kp","prior","all","column","shape","physical"]].to_csv(
        HERE/"estimates.csv",index=False,float_format="%.10g")


if __name__=="__main__":
    main()
