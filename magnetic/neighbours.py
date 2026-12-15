"""Characterize potential blending around featured objects in the AllWISE coadd."""
import numpy as np
import pandas as pd
from sample import CACHE, ROOT, SESSION
from retrieve import IRSA
from diagnostics import FEATURED
from analyze import write


def main():
    sample = pd.concat([pd.read_csv(ROOT/f, dtype={"source_id":str})
                        for f in ("sample.csv","nearby.csv")], ignore_index=True)
    s = sample[sample.name.isin(FEATURED+["2009+6216","J2013+4002","AR Sco"])].copy()
    s["idx_in"] = np.arange(1, len(s)+1)
    s["ra_in"] = s.ra - 5.5*s.pmra/3.6e6/np.cos(np.radians(s.dec))
    s["dec_in"] = s.dec - 5.5*s.pmdec/3.6e6
    cols = ("ra,dec,designation,cc_flags,nb,ext_flg,w1mpro,w1sigmpro,w2mpro,w2sigmpro,"
            "w3mpro,w3sigmpro,w4mpro,w4sigmpro")
    query = (f"SELECT {cols},TAP_UPLOAD.pos.idx_in FROM allwise_p3as_psd WHERE "
             "CONTAINS(POINT(ra,dec),CIRCLE(TAP_UPLOAD.pos.ra_in,"
             "TAP_UPLOAD.pos.dec_in,0.05))=1")
    data = s[["idx_in","ra_in","dec_in"]].to_csv(index=False,float_format="%.8f").encode("ascii")
    f = CACHE / "neighbours.csv"
    if not f.exists():
        r = SESSION.post(IRSA, data=dict(QUERY=query, FORMAT="csv", LANG="ADQL",
                REQUEST="doQuery", UPLOAD="pos,param:table", MAXREC="50000"),
                files={"table": ("positions.csv", data, "text/csv")}, timeout=180)
        r.raise_for_status()
        if not r.content.startswith(b"ra,"):
            raise ValueError(f"TAP response {r.text[:400]}")
        f.write_bytes(r.content)
    d = pd.read_csv(f,dtype={"cc_flags":str})
    assert len(d) < 50000
    d = d.merge(s[["name","idx_in","ra_in","dec_in"]], on="idx_in")
    d["sep"] = np.hypot((d.ra-d.ra_in)*np.cos(np.radians(d.dec_in))*3600,(d.dec-d.dec_in)*3600)
    rows = []
    for name,g in d.groupby("name"):
        g = g.sort_values("sep")
        a = g.iloc[0]
        if a.sep>1.5:
            continue
        row = dict(name=name,designation=a.designation,offset=a.sep,flags=a.cc_flags,
                   nblend=a.nb,extended=a.ext_flg)
        h = g.iloc[1:]
        row["next_sep"] = h.sep.min()
        for j in (1,2,3,4):
            k = f"w{j}mpro"
            det = h[h[f"w{j}sigmpro"]>0]
            row[f"mag{j}"] = a[k] if a[f"w{j}sigmpro"]>0 else np.nan
            near = det[det.sep < (20 if j==4 else 12)]
            row[f"neighbour{j}"] = near[k].min()
            if len(det):
                closest = det.sort_values(k).iloc[0]
                row[f"brightest{j}"] = closest[k]
                row[f"brightest{j}_sep"] = closest.sep
        rows.append(row)
    result = pd.DataFrame(rows)
    write(result, "neighbours.csv")
    print(result[["name","offset","flags","nblend","extended","next_sep","mag2","mag3",
                  "brightest2","brightest2_sep"]].round(3).to_string(index=False))


if __name__ == "__main__":
    main()
