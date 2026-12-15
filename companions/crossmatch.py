"""Gaia DR3-to-DR4 counterpart selection, keeping replaced and single-star solutions separate."""
from collections import defaultdict
from service import *

STAR = "gaiadr4.gaia_source"
COLUMNS = ("source_id,ra,dec,pmra,pmdec,pmra_error,pmdec_error,parallax,parallax_error,phot_g_mean_mag,"
           "bp_rp,ruwe,astrometry_origin,unreliable_astrometry,unreliable_g_photometry,blended,ipd_frac_multi_peak,"
           "radial_velocity,radial_velocity_error,rv_nb_transits,rv_renormalised_gof,rv_assumed_sb2,"
           "fraction_double_lined,phot_variable_best_class,visibility_periods_used,astrometric_excess_noise,"
           "ipd_gof_harmonic_amplitude,winning_source_id_astro,winning_source_id_phot,astrometric_params")
SINGLE = ("source_id,ruwe,astrometric_excess_noise,matched_multi_peak_transits,astrometric_matched_transits,"
          "duplicated_source,astrometric_duplicate_source_id,ipd_frac_multi_peak,ipd_frac_high_gof,"
          "ipd_frac_odd_win,spurious_class,unreliable_astrometry,sea_num_components,sea_num_detections,"
          "sea_num_transits,sea_env_flag,sea_power_ratio,sea_max_gap,num_components,blended,astro_pipeline")
FLAGS = "source_id,non_single_star,has_epoch_astrometry,has_epoch_photometry,has_epoch_rv,has_epoch_image"
BH1 = "4373465352415301632"
HD_A = "6790307049748417792"


def pos17(obj):
    ra,dec = num(obj,"ra"),num(obj,"dec")
    return ra + 1.5*num(obj,"pmra")/(3.6e6*np.cos(np.deg2rad(dec))),dec + 1.5*num(obj,"pmdec")/3.6e6


def verify_columns():
    cols = {r["column_name"] for r in load("scratch/source.csv")}
    for table,names in ((STAR,COLUMNS),("gaiadr4.all_source_astrometry",SINGLE),("gaiadr4.all_source_flags",FLAGS)):
        options = cols if table==STAR else {r["column_name"] for r in load("scratch/quality.csv") if r["table_name"]==table}
        assert set(names.split(",")) <= options, set(names.split(","))-options


def unique(table,ids,cols):
    rows = id_query(table,ids,cols,chunk=115)
    result = {d["source_id"]:d for d in rows}
    assert len(result)==len(rows)
    return result


def main():
    old = load("baseline.csv")
    assert len(old)>=62 and len(set(z["code"] for z in old))==len(old)
    for bh in id_query("gaiadr3.gaia_source",[BH1,HD_A],"source_id,ra,dec,pmra,pmdec,phot_g_mean_mag"):
        label = "BH1" if bh["source_id"] == BH1 else "HD202410A"
        old.append(dict(code=label,role="positive",stratum=label,**bh))
    print("Matching",len(old),flush=True)
    links = id_query("gaiadr4.dr3_neighbourhood",[r["source_id"] for r in old],"*","dr3_source_id",125)
    mapping=defaultdict(list)
    for r in links:
        mapping[r["dr3_source_id"]].append(r)
    wanted = {r["source_id"] for r in links if yes(r["probable_match"])}
    stars = unique(STAR,wanted,COLUMNS)
    accepted={}
    status=[]
    for src in old:
        ra,dec = pos17(src)
        code, prior = src["code"],src["source_id"]
        links = mapping[prior]
        probable = [r for r in links if yes(r["probable_match"])]
        options = [stars[r["source_id"]] for r in probable if r["source_id"] in stars]
        ang, mag = .2,.5
        if not links:
            options = query(f"SELECT {COLUMNS} FROM {STAR} WHERE {cone(ra,dec,.06)}")
            ang,mag = .05,.25
        possible=[]
        for r in options:
            dist = sep(ra,dec,num(r,"ra"),num(r,"dec"))
            dm = num(r,"phot_g_mean_mag") - num(src,"phot_g_mean_mag")
            if dist<ang and abs(dm)<mag:
                possible.append((r,dist,dm))
        reason = "ambiguous" if len(possible)>1 else "unavailable"
        sid,distance,change="","",""
        if len(possible)==1 and (links or possible[0][0]["source_id"]==prior):
            r,distance,change = possible[0]
            sid = r["source_id"]
            reason = "probable" if links else "fallback"
            accepted[code] = r
        status.append(dict(code=code,role=src["role"],stratum=src["stratum"],dr3=prior,dr4=sid,
                           match=reason,links=len(links),probable=len(probable),accepted=len(possible),
                           offset_arcsec=distance,delta_G=change))
    assert len(set(r["source_id"] for r in accepted.values()))==len(accepted)
    save("matches.csv",status)
    print("Matched",len(accepted),flush=True)
    ids=[r["source_id"] for r in accepted.values()]
    ast=unique("gaiadr4.all_source_astrometry",ids,SINGLE)
    flags=unique("gaiadr4.all_source_flags",ids,FLAGS)
    answer=[]
    for code,r in accepted.items():
        uid=r["source_id"]
        single={"agis_"+k:v for k,v in ast.get(uid,{}).items() if k!="source_id"}
        other={k:v for k,v in flags.get(uid,{}).items() if k!="source_id"}
        answer.append(dict(code=code,**r,**single,**other))
    save("stellar.csv",answer)
    print("Gaia single-source astrometry",len(ast),"flags",len(flags),flush=True)


if __name__=="__main__":
    main()
