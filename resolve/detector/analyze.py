"""Offline recovery and detector-response checks."""
from model import ROOT,PRIOR,FRAMES,PEAK,RADS,np,pd,save,measure,calibrate,design,stats


def main():
    data = pd.read_csv(ROOT/"apertures.csv.gz").merge(
        pd.read_csv(ROOT/"filled.csv.gz"),on=["designation","index"],validate="one_to_one")
    d=data.merge(FRAMES,left_on="index",right_index=True)
    results,inj,coverage,points=[],[],[],[]
    for run in PEAK:
        s=d[d.run==run]
        for mode,base,unit in [("strict","sum","gain"),("filled","corrected","unit")]:
            for radius in RADS:
                z=s.assign(raw=s[f"{base}{radius}"],unit=s[f"{unit}{radius}"]).dropna(subset="raw")
                info=dict(run=run,mode=mode,radius=radius)
                c=calibrate(z)
                if c is None:
                    target=z[z.role=="target"]
                    coverage.append(dict(**info,frames=len(target),scans=target.scan_id.nunique(),
                          calibration=np.nan,max_missing=np.nan))
                    continue
                target=c[c.role=="target"]
                coverage.append(dict(**info,frames=len(target),scans=target.scan_id.nunique(),
                    calibration=c.ncal.iloc[0],max_missing=target[f"loss{radius}"].max()))
                for r in target.itertuples():
                    points.append(dict(**info,index=r.index,raw=r.raw,frame=r.frame,
                        surface=r.surface,surface_gain=r.surface_gain))
                measure(c,run,info,results,inj)
    save(coverage,"coverage.csv")
    fits=pd.DataFrame(results)
    coefs=fits[(fits.role=="target")|(fits.method=="surface")]
    save(coefs,"fits.csv")
    save(inj,"injections.csv")
    p=pd.DataFrame(points)
    save(p,"points.csv")
    concentration=[]
    for (run,mode),g in p.groupby(["run","mode"]):
        z=g.pivot(index="index",columns="radius",values="surface")
        for large in [3.5,5.]:
            common=z.reindex(columns=[2.,large]).dropna()
            f=FRAMES.loc[common.index]
            result=design(f,run)
            row=dict(run=run,mode=mode,outer=large,scans=f.scan_id.nunique())
            if result is not None:
                m,_=result
                c,e,_,_=stats(m,(common[2.]/common[large]).to_numpy()[:,None],np.array([0]))
                row.update(cosine=c[0],error=e[0])
            concentration.append(row)
    save(concentration,"concentration.csv")
    print(coefs.query("role=='target' and method=='surface'").to_string(index=False))
    print(pd.DataFrame(inj).groupby(["run","mode","signal"])[["count","passed"]].sum())


if __name__=="__main__":
    main()
