"""Descriptive unWISE band-centre and radio context for stars with astrometric anomalies."""
from service import *
import re

BASE="https://raw.githubusercontent.com/contardog/NotATechnosignatureSearch/fc257c9c3fd54f4edb7e94d61cc5b9a20b27bc2b/"
TAP="https://irsa.ipac.caltech.edu/TAP/sync"
COLS=("unwise_objid,ra_1,dec_1,ra_2,dec_2,dx_1,dx_2,dy_1,dy_2,flux_1,flux_2,dflux_1,dflux_2,"
      "qf_1,qf_2,rchi2_1,rchi2_2,fracflux_1,fracflux_2,nm_1,nm_2,flags_unwise_1,flags_unwise_2,coadd_id")
CHECK=("C23","C36","C43","C34","C05","C37","C41","C50")


def table():
    path=ROOT.parent/"switching"/"scratch"/"all.csv"
    if not path.exists():
        path=SCR/"cohort.csv"
        if not path.exists():
            r=SESSION.get(BASE+"53candidates_allcol.csv",timeout=(15,60))
            r.raise_for_status()
            path.write_bytes(r.content)
    b=path.read_bytes()
    assert hashlib.sha1(f"blob {len(b)}\0".encode()+b).hexdigest()=="e5fd4b6c538c2ab82705c0179e3bb4f6277e21bd"
    d=pd.read_csv(io.BytesIO(b),dtype={"Gaia DR3 source ID":str})
    d.index=["C%02d"%(i+1) for i in range(len(d))]
    return d


def around(code,row):
    ra,dec=row.ra_gaia,row.dec_gaia
    text=f"""SELECT {COLS} FROM unwise_2019
      WHERE CONTAINS(POINT('ICRS',ra,dec),CIRCLE('ICRS',{ra:.10f},{dec:.10f},0.3))=1
      AND flux_1 BETWEEN {row.flux_w1/3:.5f} AND {row.flux_w1*3:.5f}
      AND flux_2 BETWEEN {row.flux_w2/3:.5f} AND {row.flux_w2*3:.5f}
      AND qf_1>.9 AND qf_2>.9 AND fracflux_1>.85 AND fracflux_2>.85
      AND flags_unwise_1=0 AND flags_unwise_2=0"""
    file=SCR/(code+"_unwise_"+SHA(text.encode())[:12]+".csv")
    if not file.exists():
        time.sleep(2.)
        r=SESSION.get(TAP,params=dict(REQUEST="doQuery",LANG="ADQL",QUERY=text,FORMAT="csv",MAXREC=20000),timeout=(20,120))
        r.raise_for_status()
        assert r.content.startswith(b"unwise_objid"),r.text[:160]
        file.write_bytes(r.content)
    frame=pd.read_csv(file).drop_duplicates("unwise_objid")
    assert len(frame)<20000
    return frame


def offsets():
    tab=table()
    results=[]
    for code in CHECK:
        r=tab.loc[code]
        records=around(code,r)
        # Work in one local tangent plane. The target offset comes from the
        # published table, which provides extra digits compared with the TAP export.
        c=np.cos(np.deg2rad(r.dec_gaia))
        d=3600*np.array([(r.ra12_w2-r.ra12_w1)*c,r.dec12_w2-r.dec12_w1])
        for method in ("same_tile","matched_snr","high_chi2"):
            frame=records[(records.unwise_objid!=r.unwise_objid)&(records.coadd_id==r.coadd_id)].copy()
            e=np.hypot(np.hypot(frame.dx_1,frame.dy_1),np.hypot(frame.dx_2,frame.dy_2))
            e0=np.hypot(np.hypot(r.dx_w1,r.dy_w1),np.hypot(r.dx_w2,r.dy_w2))
            if method!="same_tile":
                frame=frame[e.between(e0*.6,e0*1.67)]
            if method=="high_chi2":
                frame=frame[frame.rchi2_1.between(.5*r.rchi2_w1,2*r.rchi2_w1)]
            if len(frame)<5:
                continue
            xy=3600*np.c_[(frame.ra_2-frame.ra_1)*c,frame.dec_2-frame.dec_1]
            xy=xy[np.isfinite(xy).all(axis=1)]
            ctr=np.median(xy,axis=0)
            dist=np.linalg.norm(xy-ctr,axis=1)
            resid=d-ctr
            off=np.linalg.norm(resid)
            rank=(1+np.sum(dist>=off))/(1+len(dist))
            f1=1-10**(-.4*(r.mean_pred_W1_mag-r.mag_w1_vg))
            f2=1-10**(-.4*(r.mean_pred_W2_mag-r.mag_w2_vg))
            results.append(dict(code=code,method=method,ref_n=len(xy),east=d[0],north=d[1],
                                median_e=ctr[0],median_n=ctr[1],residual_arcsec=off,
                                median_radial=np.median(dist),p95_radial=np.quantile(dist,.95),empirical_tail=rank,
                                excess_share_w1=f1,excess_share_w2=f2,
                                implied_separation=off/abs(f2-f1),rchi2_1=r.rchi2_w1,rchi2_2=r.rchi2_w2))
        save("colour_offsets.csv",results)
        print(code,len(records),flush=True)


def radio():
    file=SCR/"racs.tsv"
    if not file.exists():
        params={"-source":"J/other/PASA/38.58/galcut","-c":"311.9856856 +18.5425245","-c.rs":25,
                "-out.max":20,"-out.add":"_r,_RAJ,_DEJ","-sort":"_r"}
        r=SESSION.get("https://vizier.cfa.harvard.edu/viz-bin/asu-tsv",params=params,timeout=(20,50))
        r.raise_for_status()
        assert b"RACS_2056+18A_5712" in r.content
        file.write_bytes(r.content)
    txt=[s for s in file.read_text(encoding="utf-8").splitlines() if s.strip() and not s.startswith("#")]
    obj=next(csv.DictReader([txt[0],*txt[3:]],delimiter="\t"))
    src=next(s for s in load("stellar.csv") if s["code"]=="C23")
    dt=(num(obj,"MJD")-(2451545.+17.5*365.25-2400000.5))/365.25
    dx=3600*np.cos(np.deg2rad(num(src,"dec")))*(num(obj,"_RAJ2000")-num(src,"ra"))-dt*num(src,"pmra")*.001
    dy=3600*(num(obj,"_DEJ2000")-num(src,"dec"))-dt*num(src,"pmdec")*.001
    details={k:obj[k].strip() for k in ("RACS-DR1","ID","MJD","_RAJ2000","_DEJ2000","e_RAJ2000","e_DEJ2000","Ftot","e_Ftot","Fpk","e_Fpk")}
    save("racs.csv",[dict(**details,sky_offset_east=dx,sky_offset_north=dy,sky_distance=np.hypot(dx,dy))])


if __name__=="__main__":
    radio()
    offsets()
