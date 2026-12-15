"""Inspect close all-source entries and missing main-catalogue primary parallaxes."""
from service import *
from wide import fetch_fields,stats,acceptable,geometry


def components():
    extra=load("extra.csv")
    ids=[r["source_id"] for r in extra]
    parts=[("all_source_flags","source_id,in_gaia_source,has_epoch_astrometry,has_epoch_image,has_epoch_photometry,has_residual_image"),
           ("all_source_photometry","source_id,raw_g_mean_mag,phot_g_mean_mag,phot_g_n_obs,phot_bp_n_obs,phot_rp_n_obs"),
           ("all_source_astrometry","source_id,ra_error,dec_error,matched_transits,matched_multi_peak_transits,astrometric_n_good_obs_al,astrometric_params")]
    out=[dict(code=r["code"],source_id=r["source_id"],sep_arcsec=r["sep_arcsec"]) for r in extra]
    for table,cols in parts:
        d={z["source_id"]:z for z in id_query("gaiadr4."+table,ids,cols)}
        for r in out:
            r.update(d.get(r["source_id"],{}))
    save("extra_details.csv",out)


def repeat():
    stars=load("stellar.csv")
    missing=[r for r in stars if r["code"].startswith("C") and not acceptable(r)]
    print("missing",len(missing),flush=True)
    records=id_query("gaiadr4.nss_acceleration_astro",[x["source_id"] for x in missing],
                     "source_id,solution_type,ra,dec,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error")
    subset={x["source_id"]:x for x in records}
    patched=[dict(x,**subset[x["source_id"]]) for x in missing if x["source_id"] in subset]
    if not patched:
        return
    fields=fetch_fields(patched)
    out=[]
    for s in patched:
        ra,dec=num(s,"ra"),num(s,"dec")
        count=ngood=nmatch=0
        for c in fields[s["code"]]:
            q=stats(s,c,sep(ra,dec,num(c,"ra"),num(c,"dec")))
            if q["annulus"]:
                count+=1
                ngood+=q["quality"]
                nmatch+=q["wide"]
        out.append(dict(code=s["code"],**subset[s["source_id"]],n=count,n_quality=ngood,n_match=nmatch))
    save("alternate_centres.csv",out)


if __name__=="__main__":
    components()
    repeat()
