"""Aggregate controls, exact same-scan catalog contrasts and decision gates."""
from model import ROOT,PRIOR,FRAMES,save,np,pd,design,stats


def main():
    c=pd.read_csv(ROOT/"defects.csv.gz")
    cols=["run","radius"]
    rows=[]
    for key,g in c.groupby(cols):
        n=g[["index","control"]].drop_duplicates().shape[0]
        rows.append(dict(run=key[0],radius=key[1],trials=len(g),stars=g.control.nunique(),
                    star_frames=n,distinct_frames=g["index"].nunique(),
                    defect_frames=g.defect.nunique(),q90=np.quantile(abs(g.error),.9)))
    save(rows,"mask_tests.csv")
    f=pd.read_csv(ROOT/"fits.csv").query('mode=="filled" and radius==3.5')
    points=pd.read_csv(ROOT/"points.csv").query('mode=="filled" and radius==3.5')
    inj=pd.read_csv(ROOT/"injections.csv").query('mode=="filled"')
    archive=pd.read_csv(PRIOR.parent/"phase/wise.csv").query("source=='LHS1817' and band==2")
    old=pd.read_csv(PRIOR/"catalog_match.csv").query("band==2")
    rows=[]
    for run,g in f.groupby("run"):
        z=points[points.run==run].merge(FRAMES.drop(columns="run"),left_on="index",right_index=True)
        a=z.merge(archive[["scan_id","frame_num","relative"]],on=["scan_id","frame_num"],validate="one_to_one")
        assert len(a)==len(z)
        fit,_=design(a,run)
        same=stats(fit,a.relative.to_numpy()[:,None],np.array([0]))[0][0]
        all_scans=old[old.run==run].iloc[0]
        duplicate=z[z.scan_id.duplicated(keep=False)].sort_values("mjd")
        target=g[g.role=="target"].set_index("method")
        t=target.loc["surface"]
        controls=g[g.role=="test"]
        mask=[q for q in pd.read_csv(ROOT/"mask_tests.csv").itertuples()
              if q.run==run and q.radius==3.5][0]
        base=dict(run=run,n=t.n,coefficient=t.cosine,error=t.error,delete_minimum=t.minimum,
            catalog=all_scans.signed_mJy/all_scans["mean"],catalog_same=same,
            raw=target.loc["raw","cosine"],frames=target.loc["frame","cosine"],
            detector=target.loc["surface_gain","cosine"],
            repeat=(duplicate.surface.diff().iloc[-1]/duplicate.surface.mean()
                    if len(duplicate) else np.nan))
        for selection in ("all","matched"):
            sample=controls if selection=="all" else controls[controls.matched]
            rates=inj[(inj.run==run)&inj.designation.isin(sample.designation)].groupby(
                "signal")[["count","passed"]].sum()
            total=rates.loc[0,"count"]
            yes,blank,no=rates.loc[.056,"passed"],rates.loc[0,"passed"],rates.loc[-.056,"passed"]
            eligible=mask.trials>=20 and mask.q90<.015 and yes>=.8*total and blank<=.1*total
            rows.append(dict(**base,stars=selection,nstars=len(sample),largest=sample.cosine.max(),
                    positive=yes,null=blank,negative=no,trials=total,
                    passed=eligible and t.passed and t.cosine>controls.cosine.max()))
    save(rows,"summary.csv")
    print(pd.DataFrame(rows).T.to_string())


if __name__=="__main__":
    main()
