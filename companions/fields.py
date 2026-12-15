"""Look for overlooked close detections in the all-source catalogue and trace DR3 counterparts."""
from collections import defaultdict
from service import *
from crossmatch import pos17
from wide import stats

COLS=("source_id,ra,dec,pmra,pmdec,parallax,parallax_error,pmra_error,pmdec_error,ruwe,"
      "ipd_frac_multi_peak,astrometric_duplicate_source_id,duplicated_source,unreliable_astrometry,"
      "spurious_class,visibility_periods_used,matched_semesters,astrometric_matched_transits")
PREV="source_id,ra,dec,pmra,pmdec,parallax,parallax_error,ruwe,duplicated_source,phot_g_mean_mag,bp_rp"


def survey(stars):
    labels={s["source_id"]:s["code"] for s in stars}
    rows=id_query("gaiadr4.nss_multiplicity",list(labels),"source_id,number_of_pairs,related_sources",chunk=145)
    save("multiplicity.csv",[dict(code=labels[x["source_id"]],**x) for x in rows],
         ["code","source_id","number_of_pairs","related_sources"])
    targets=[r for r in stars if "_" not in r["code"] and r["code"]!="BH1"]
    output=[]
    for i,batch in enumerate(groups(targets,8)):
        sky=" OR ".join(cone(num(s,"ra"),num(s,"dec"),7.2) for s in batch)
        rows=query(f"SELECT {COLS} FROM gaiadr4.all_source_astrometry WHERE {sky}",timeout=160)
        for s in batch:
            for z in rows:
                ang=sep(num(s,"ra"),num(s,"dec"),num(z,"ra"),num(z,"dec"))
                if z["source_id"]!=s["source_id"] and ang<=7.:
                    output.append(dict(code=s["code"],sep_arcsec=ang,**z))
        print("all-source",i+1,len(rows),flush=True)
    save("extra.csv",output,["code","sep_arcsec",*COLS.split(",")])


def verify(stars):
    pivot={r["code"]:r for r in stars}
    data=defaultdict(list)
    for name in ("neighbours","wide","environment","extra"):
        for z in load(name+".csv"):
            k=z["code"]
            if "_" in k or z.get("site","real")!="real" or k=="BH1":
                continue
            if name=="environment" and z["matched_to_parent"]=="1":
                continue
            data[k].append(dict(kind=name,**z))
    previous={}
    for batch in groups(sorted(data),8):
        text=" OR ".join(cone(num(pivot[k],"ra"),num(pivot[k],"dec"),
                              max(10.,max(num(q,"sep_arcsec",0.) for q in data[k])+2.)) for k in batch)
        recs=query(f"SELECT {PREV} FROM gaiadr3.gaia_source WHERE {text}")
        for k in batch:
            previous[k]=recs
    answer=[]
    for k in sorted(data):
        prim=pivot[k]
        for x in data[k]:
            ra,dec=num(x,"ra"),num(x,"dec")
            d=lambda y:sep(ra,dec,*pos17(y)) if np.isfinite(num(y,"pmra")+num(y,"pmdec")) else sep(ra,dec,num(y,"ra"),num(y,"dec"))
            y=min(previous[k],key=d)
            dp=sep(num(prim,"ra"),num(prim,"dec"),ra,dec)
            dx=((ra-num(prim,"ra")+180.)%360.-180.)*3600*np.cos(np.deg2rad(num(prim,"dec")))
            dy=(dec-num(prim,"dec"))*3600
            answer.append(dict(code=k,kind=x["kind"],source_id=x["source_id"],east_arcsec=dx,north_arcsec=dy,
                               sep_arcsec=dp,G=x.get("phot_g_mean_mag"),deltaG=num(x,"phot_g_mean_mag")-num(prim,"phot_g_mean_mag"),
                               nearest_dr3=y["source_id"],offset_arcsec=d(y),same_id=int(y["source_id"]==x["source_id"]),
                               distance_cut=int(d(y)<.3),dr3_G=y["phot_g_mean_mag"],dr3_ruwe=y["ruwe"]))
    save("component_checks.csv",answer)


if __name__=="__main__":
    stars=load("stellar.csv")
    survey(stars)
    verify(stars)
