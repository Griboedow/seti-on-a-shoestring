"""Read NSS tables directly even if a flag is unset, and query source-environment components."""
from collections import defaultdict
from service import *

TABLES=("two_body_orbit","multiple_orbits","acceleration_astro","vim_fl","non_linear_spectro",
        "resolved_pair","masses")
WANTED = ("source_id source_id_secondary solution_type subtype flags significance gof parallax parallax_error "
          "period period_error semi_major_axis semi_major_axis_error eccentricity eccentricity_error "
          "inclination inclination_error t_periastron t_periastron_error arg_periastron pos_ascending_node "
          "mass_function mass_ratio g_luminosity_ratio semi_amplitude_primary semi_amplitude_primary_error "
          "semi_amplitude_secondary center_of_mass_velocity acceleration_ra acceleration_dec "
          "acceleration_ra_error acceleration_dec_error acceleration_rho astrometric_jitter "
          "astrometric_n_good_obs_al astrometric_n_obs_al efficiency rv_n_good_obs_primary "
          "period2 semi_major_axis2 degree_of_trend first_derivative_velocity first_derivative_velocity_error "
          "separation separation_au physical_flags curvature_relative_motion_significance "
          "combination_method flag m1 m1_lower m1_upper m2 m2_lower m2_upper fluxratio fluxratio_upper").split()
SEA = ("parent_source_id,source_id,parent_env_flag,matched_to_parent,distance_to_parent_source,matched,"
       "astrometric_duplicate_source_id,astrometry_origin,ra,dec,pmra,pmdec,parallax,parallax_error,"
       "pmra_error,pmdec_error,ra_error,dec_error,phot_g_mean_mag,phot_g_n_obs,astrometric_dof,astrometric_chi2")


def metadata():
    path = SCR/"nss.csv"
    if path.exists():
        rows=load("scratch/nss.csv")
    else:
        rows=query("SELECT table_name,column_name FROM TAP_SCHEMA.columns WHERE table_name LIKE 'gaiadr4.nss_%'")
    result=defaultdict(set)
    for r in rows:
        result[r["table_name"]].add(r["column_name"])
    return result


def astro(r):
    if r["table"].endswith("_supp"):
        return False
    if r["table"] in ("acceleration_astro","multiple_orbits","vim_fl"):
        return True
    return r["table"]=="two_body_orbit" and r["solution_type"].startswith(("Orbital","AstroSpectro","VIMO"))


def direct(stars):
    labels={s["source_id"]:s["code"] for s in stars}
    schema=metadata()
    out=[]
    for suffix in ("","_supp"):
        for stem in TABLES:
            name=stem+suffix
            tab="gaiadr4.nss_"+name
            if tab not in schema:
                assert suffix and stem in ("vim_fl","non_linear_spectro")
                continue
            fields=[k for k in WANTED if k in schema[tab]]
            assert "source_id" in fields
            keys=["source_id","source_id_secondary"] if stem=="resolved_pair" else ["source_id"]
            found = set()
            for key in keys:
                matches=id_query(tab,list(labels),",".join(fields),key,chunk=145)
                for rec in matches:
                    for side in keys:
                        if rec[side] not in labels:
                            continue
                        label=labels[rec[side]]
                        identity=(label,tuple(sorted(rec.items())))
                        if identity in found:
                            continue
                        found.add(identity)
                        out.append(dict(code=label,table=name,component=side,**rec))
            print(name,len(found),flush=True)
            save("solutions.csv",out,["code","table","component",*WANTED])
    assert any(q["code"]=="BH1" and astro(q) and 184<float(q["period"])<187 for q in out)
    return out


def environment(stars):
    labels={s["source_id"]:s["code"] for s in stars}
    rows=id_query("gaiadr4.gaia_source_environment",list(labels),SEA,name="parent_source_id",chunk=125)
    answer=[]
    for r in rows:
        answer.append(dict(code=labels[r["parent_source_id"]],**r))
    answer.sort(key=lambda t:(t["code"],num(t,"distance_to_parent_source")))
    save("environment.csv",answer,["code",*SEA.split(",")])
    print("environment",len(answer),flush=True)


def main():
    stars=load("stellar.csv")
    direct(stars)
    environment(stars)


if __name__=="__main__":
    main()
