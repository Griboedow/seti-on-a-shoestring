"""Search an annulus and translated copies, using a conservative escape-speed envelope."""
import numpy as np
from service import *

NEIGH = ("source_id,ra,dec,phot_g_mean_mag,bp_rp,parallax,parallax_error,pmra,pmdec,pmra_error,pmdec_error,"
         "unreliable_astrometry,unreliable_g_photometry,blended,astrometry_origin,ruwe,ipd_frac_multi_peak,"
         "radial_velocity,radial_velocity_error")
OFFSETS = ("real","north","east","south","west")
KMS_PER_AU_YR=4.74047046
ESCAPE=42.1219


def search_radius(src):
    return min(120.,20.*num(src,"parallax",0.))


def geometry(src):
    p=num(src,"parallax")
    max_angle=search_radius(src)
    low=max(1000.,6000./p) if p>0 else np.inf
    high=1000.*max_angle/p if p>0 else 0
    return low,high


def centers(src):
    ra,dec=np.deg2rad([num(src,"ra"),num(src,"dec")])
    r=np.deg2rad(search_radius(src)*2.5/3600.)
    yield num(src,"ra"),num(src,"dec")
    for phi in np.deg2rad([0.,90.,180.,270.]):
        lat=np.arcsin(np.sin(dec)*np.cos(r)+np.cos(dec)*np.sin(r)*np.cos(phi))
        lon=ra+np.arctan2(np.sin(phi)*np.sin(r)*np.cos(dec),np.cos(r)-np.sin(dec)*np.sin(lat))
        yield np.rad2deg(lon)%360.,np.rad2deg(lat)


def fetch_fields(stars):
    fields={}
    for n,batch in enumerate(groups(stars,8)):
        limits=[max(7.,3.5*search_radius(s))+.2 for s in batch]
        text=" OR ".join(cone(num(s,"ra"),num(s,"dec"),lim) for s,lim in zip(batch,limits))
        records=query(f"SELECT {NEIGH} FROM gaiadr4.gaia_source WHERE {text}",timeout=160)
        ra=np.asarray([num(r,"ra") for r in records])
        de=np.asarray([num(r,"dec") for r in records])
        for s,lim in zip(batch,limits):
            d=sep(num(s,"ra"),num(s,"dec"),ra,de)
            local=[records[i] for i in np.flatnonzero(d<lim)]
            assert sum(o["source_id"]==s["source_id"] for o in local)==1,s["code"]
            fields[s["code"]]=[o for o in local if o["source_id"]!=s["source_id"]]
        print("sky",n+1,len(records),batch[0]["code"],flush=True)
    return fields


def acceptable(src):
    keys=("parallax","parallax_error","pmra","pmdec","pmra_error","pmdec_error")
    if not all(np.isfinite(num(src,k)) for k in keys):
        return False
    return bool(not yes(src["unreliable_astrometry"]) and num(src,"parallax_error")>0 and
                num(src,"parallax")>=5*num(src,"parallax_error") and
                min(num(src,"pmra_error"),num(src,"pmdec_error"))>0)


def stats(s,c,sep_arc):
    p=num(s,"parallax")
    r=1000.*sep_arc/p if p>0 else np.inf
    dp=num(c,"parallax")-p
    ep=np.sqrt(num(s,"parallax_error")**2+num(c,"parallax_error")**2+.03**2)
    dpm=np.hypot(num(c,"pmra")-num(s,"pmra"),num(c,"pmdec")-num(s,"pmdec"))
    err=lambda k: np.sqrt(num(s,k+"_error")**2+num(c,k+"_error")**2+.03**2)
    epm=max(err("pmra"),err("pmdec"))
    limit=ESCAPE*np.sqrt(3./r)*p/KMS_PER_AU_YR if r>0 and p>0 else np.nan
    km=dpm/p*KMS_PER_AU_YR if p>0 else np.nan
    qual=acceptable(c)
    match=qual and abs(dp)<=3*ep and dpm<limit+2*epm
    geometric=bool(1000.<=r<=20000. and 6.<sep_arc<=120.)
    return dict(sep_arcsec=sep_arc,projected_au=r,delta_plx_mas=dp,plx_error_mas=ep,delta_pm=dpm,
                pm_error=epm,escape_pm=limit,projected_kms=km,quality=int(qual),kinematic=int(match),
                annulus=int(geometric),wide=int(geometric and match))


def classify(stars,fields):
    counts, matches, close = [],[],[]
    for s in stars:
        code=s["code"]
        candidates=fields[code]
        radius=search_radius(s)
        low,high=geometry(s)
        ok=acceptable(s) and low<high
        count=dict(code=code,source_id=s["source_id"],primary_ok=int(acceptable(s)),eligible=int(ok),
                   low_au=low,high_au=high,max_arcsec=radius,nearby=0,nearby_good=0,inside_10k=0)
        for label,(ra,dec) in zip(OFFSETS,centers(s)):
            count[label]=0
            count[label+"_tried"]=0
            count[label+"_quality"]=0
            for c in candidates:
                distance=sep(ra,dec,num(c,"ra"),num(c,"dec"))
                if distance>max(radius,7. if label=="real" else 0.):
                    continue
                q=stats(s,c,distance)
                if label=="real" and distance<=7.:
                    dx=((num(c,"ra")-ra+180.)%360.-180.)*3600*np.cos(np.deg2rad(dec))
                    dy=(num(c,"dec")-dec)*3600
                    close.append(dict(code=code,east_arcsec=dx,north_arcsec=dy,**c,**q))
                    if distance<=6.:
                        count["nearby"]+=1
                        count["nearby_good"]+=q["quality"]
                if not q["annulus"]:
                    continue
                count[label+"_tried"]+=1
                count[label+"_quality"]+=q["quality"]
                if q["wide"]:
                    count[label]+=1
                    if label=="real" and q["projected_au"]<=10000:
                        count["inside_10k"]+=1
                    matches.append(dict(code=code,site=label,**c,**q))
        counts.append(count)
    summary=list(stats(stars[0],stars[1],1.).keys())
    save("neighbours.csv",sorted(close,key=lambda z:(z["code"],z["sep_arcsec"])),
         ["code","east_arcsec","north_arcsec",*NEIGH.split(","),*summary])
    save("wide.csv",sorted(matches,key=lambda z:(z["code"],z["site"],z["sep_arcsec"])),
         ["code","site",*NEIGH.split(","),*summary])
    save("counts.csv",counts)
    print("annulus",len(matches),"close",len(close),flush=True)


def main():
    stars=load("stellar.csv")
    fields=fetch_fields(stars)
    classify(stars,fields)


if __name__=="__main__":
    main()
