"""Choose nearby controls before inspecting Gaia DR4 outcomes."""
from service import *
import math

FIELDS = ("source_id,ra,dec,pmra,pmdec,parallax,parallax_error,phot_g_mean_mag,bp_rp,ruwe,"
          "teff_gspphot,ebpminrp_gspphot,b,non_single_star,duplicated_source,ipd_frac_multi_peak")
TABLE = "gaiadr3.gaia_source"
KEYS = ["phot_g_mean_mag","bp_rp","parallax","ruwe"]


def local(primary,excluded):
    g,c,p,r = [num(primary,k) for k in KEYS]
    ra,dec = num(primary,"ra"), num(primary,"dec")
    text = f"""SELECT {FIELDS} FROM {TABLE} WHERE {cone(ra,dec,7200)}
    AND abs(b)>10 AND parallax_over_error>10 AND phot_g_mean_mag<16
    AND teff_gspphot BETWEEN 4000 AND 7000 AND ebpminrp_gspphot IS NOT NULL
    AND ruwe<1.4 AND non_single_star=0 AND duplicated_source='false'
    AND phot_g_mean_mag BETWEEN {g-.75:.10f} AND {g+.75:.10f}
    AND bp_rp BETWEEN {c-.2:.10f} AND {c+.2:.10f}
    AND parallax BETWEEN {p*math.exp(-.4):.10f} AND {p*math.exp(.4):.10f}
    AND ruwe BETWEEN {r-.15:.10f} AND {r+.15:.10f}"""
    rows = query(text,timeout=140)
    ans = []
    for z in rows:
        if z["source_id"] in excluded:
            continue
        gp,cp,pp,rp = [num(z,k) for k in KEYS]
        d = sep(ra,dec,num(z,"ra"),num(z,"dec"))/3600.
        score = ((gp-g)/.35)**2+((cp-c)/.10)**2+(math.log(pp/p)/.22)**2+((rp-r)/.08)**2+d*d
        ans.append(dict(z,distance_deg=f"{d:.8g}",score=f"{score:.8g}"))
    ans.sort(key=lambda t:(num(t,"score"),int(t["source_id"])))
    return ans


def isolated_rows(rows):
    for batch in groups(rows,8):
        text = " OR ".join(cone(num(r,"ra"),num(r,"dec"),5.05) for r in batch)
        sources=query(f"SELECT source_id,ra,dec FROM {TABLE} WHERE {text}")
        for z in batch:
            d = {s["source_id"]:sep(num(z,"ra"),num(z,"dec"),num(s,"ra"),num(s,"dec")) for s in sources}
            assert z["source_id"] in d
            if sum(value<=5. for value in d.values())==1:
                yield z


def main():
    targets = load("targets.csv")
    ids = {t["dr3"] for t in targets}
    raw = id_query(TABLE,ids,FIELDS)
    lookup = {r["source_id"]:r for r in raw}
    assert ids==set(lookup)
    out = []
    for t in targets:
        row=lookup[t["dr3"]]
        out.append(dict(code=t["code"],role="target",stratum=t["code"],**row))
    save("baseline.csv",out)
    exclude=ids.copy()
    for t in targets[:53]:
        row=lookup[t["dr3"]]
        candidates=local(row,exclude)
        wanted = []
        for obj in isolated_rows(candidates):
            wanted.append(obj)
            if len(wanted)==4:
                break
        for n,z in enumerate(wanted):
            out.append(dict(code=t["code"]+"_"+str(n+1),role="control",stratum=t["code"],**z))
            exclude.add(z["source_id"])
        print(t["code"],len(candidates),len(wanted),flush=True)
        save("baseline.csv",out)
    assert len(out)==len({r["source_id"] for r in out})


if __name__=="__main__":
    main()
