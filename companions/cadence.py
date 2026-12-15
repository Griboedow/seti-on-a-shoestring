"""Retrieve follow-up diagnostics around the single period-search flag and catalogue detections."""
from retrieve_epochs import *
from crossmatch import COLUMNS
from service import *

C48="2095551965773599360"
SELECT=["C23","C36","C43","C34","C48","BH1"]
COLOR="CHROMATIC"
PHOT="EPOCH_PHOTOMETRY"
rr.PRODUCTS[COLOR]=rr.PRODUCTS[AST]
EPOCH_COLUMNS={COLOR:"source_id transit_id colour_factor_al ac_rate zeta gates".split(),
               PHOT:rr.PRODUCTS[PHOT][2]}


def extras(client,sid,prod):
    p=path(sid,prod)
    if not p.exists():
        manifest=client.manifest(prod)
        fields=EPOCH_COLUMNS[prod]
        z={k:[] for k in fields}
        for url,g,piece in rr.targets(client,rr.paths(manifest,prod,int(sid)),int(sid),fields):
            for key,vals in piece.items():
                z[key].extend(vals)
        assert set(z["source_id"])=={int(sid)}
        arrays={}
        for key,vals in z.items():
            if any(isinstance(v,list) for v in vals):
                vals=[v if v is not None else [np.nan]*10 for v in vals]
            arrays[key]=np.asarray(vals,dtype=np.int64 if key in ("source_id","transit_id") else float)
        np.savez(p,**arrays)
    return fetch(client,sid,prod)


def neighbours():
    s=next(r for r in load("stellar.csv") if r["code"]=="C48")
    ra,dec=num(s,"ra"),num(s,"dec")
    text=f"""SELECT source_id,ra,dec,phot_g_mean_mag,bp_rp,ruwe,astrometric_params,astrometry_origin
      FROM gaiadr4.gaia_source WHERE {cone(ra,dec,.25*3600)}
      AND phot_g_mean_mag BETWEEN 15.35 AND 15.98 AND bp_rp BETWEEN 0.80 AND 1.58"""
    res=query(text)
    excluded={z["source_id"] for z in load("stellar.csv")}
    for r in res:
        r["distance_arcsec"]=sep(ra,dec,num(r,"ra"),num(r,"dec"))
    bydistance=sorted([r for r in res if r["source_id"] not in excluded],key=lambda q:q["distance_arcsec"])
    a=bydistance[:16]
    b=[r for r in bydistance if r["astrometric_params"]=="95" and r not in a][:8]
    rows=[dict(code=f"L{i+1:02d}",**r) for i,r in enumerate(a+b)]
    print("C48 additional comparison stars",len(rows),flush=True)
    save("local_stars.csv",rows)
    return rows


def main():
    c=rr.Client()
    rows=[s for s in load("stellar.csv") if s["code"] in SELECT]
    sky=neighbours()
    out=[]
    for r in rows+sky:
        code,sid=r["code"],r["source_id"]
        for prod in ([AST] if code.startswith("L") else ["RV"]+([PHOT,COLOR] if code=="C48" else [])):
            fun=extras if prod in EPOCH_COLUMNS else fetch
            mode,n,h=fun(c,sid,prod)
            print(code,prod,mode,n,c.total,flush=True)
            out.append(dict(code=code,source_id=sid,product=prod,visits=n,sha256=h))
            save("diagnostic_inputs.csv",out)
    attrs=id_query("gaiadr4.ap_xp",[s["source_id"] for s in rows],"source_id,teff_gspphot,logg_gspphot,mh_gspphot,ag_gspphot,ebpminrp_gspphot,radius_gspphot,mass_gspphot,mass_flame,flags_flame")
    labels={s["source_id"]:s["code"] for s in rows}
    save("attributes.csv",[dict(code=labels[x["source_id"]],**x) for x in attrs])


if __name__=="__main__":
    main()
