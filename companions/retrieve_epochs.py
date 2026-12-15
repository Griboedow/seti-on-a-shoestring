"""Select individual DR4 visits by indexed ranges, with DataLink for missing targets."""
from service import *
import sys
import zipfile
from astropy.io import fits

sys.dont_write_bytecode=True
sys.path.insert(0,str(ROOT.parent/"scanpairs"/"bulk"))
import retrieve as rr

rr.SCR=SCR
rr.PRODUCTS["RV"]=("Spectroscopy/RvsEpochParametersSingle/","RV.txt",[])
AST="EPOCH_ASTROMETRY"
ASTFIELDS=("source_id transit_id obs_time_tcb obs_time_bary_corr scan_pos_angle "
           "parallax_factor_al centroid_pos_al centroid_pos_error_al used_by_agis_al").split()
RVFIELDS=("source_id transit_id rv_validity_flag rv_invalid_reason radial_velocity radial_velocity_error "
          "obs_time_rv obs_time_bary_corr outlier_status rv_assumed_sb2").split()
A="6790307049748417792"
B="6790307118467895040"
BH="4373465352415301632"


def path(sid,prod=AST):
    return SCR/(str(sid)+"_"+prod+".npz")


def via_datalink(sid):
    params=dict(VALID_DATA="false",ID=str(sid),RELEASE="Gaia DR4",DATA_STRUCTURE="DATAMODEL_GAIA",
                FORMAT="fits",RETRIEVAL_TYPE=AST,USE_ZIP_ALWAYS="true")
    r=SESSION.get("https://gea.esac.esa.int/data-server/data",params=params,timeout=(20,180))
    r.raise_for_status()
    with zipfile.ZipFile(io.BytesIO(r.content)) as archive:
        files=[f for f in archive.namelist() if f.lower().endswith(".fits")]
        if not files:
            return {}
        assert len(files)==1
        with fits.open(io.BytesIO(archive.read(files[0]))) as hdul:
            data=hdul[1].data
            return {k:np.stack(data[k]).tolist() for k in ASTFIELDS}


def fetch(client,sid,prod=AST,datalink=False):
    target=path(sid,prod)
    mode="cached"
    if not target.exists():
        mode="bulk"
        fields=RVFIELDS if prod=="RV" else ASTFIELDS
        lines=client.manifest(prod)
        urls=rr.paths(lines,prod,int(sid))
        z={k:[] for k in fields}
        for url,g,piece in rr.targets(client,urls,int(sid),fields):
            for key,vals in piece.items():
                z[key].extend(vals)
        if not z["source_id"] and datalink:
            mode="datalink"
            z=via_datalink(sid)
        if not z or not z["source_id"]:
            return "absent",0,""
        assert set(z["source_id"])=={int(sid)}
        arrays={}
        for k,vals in z.items():
            if k in ("source_id","transit_id"):
                a=np.asarray(vals,np.int64)
            elif any(isinstance(v,list) for v in vals):
                assert set(len(v) for v in vals if v is not None)=={10},k
                a=np.asarray([v if v is not None else [np.nan]*10 for v in vals],float)
            elif any(isinstance(v,str) for v in vals):
                a=np.asarray(vals,str)
            else:
                a=np.asarray(vals,float)
            arrays[k]=a
        np.savez(target,**arrays)
    h=hashlib.sha256()
    with np.load(target,allow_pickle=False) as arrays:
        order=np.argsort(arrays["transit_id"])
        for k in sorted(arrays.files):
            v=arrays[k][order]
            if v.dtype.kind=="f":
                v[np.isnan(v)]=np.nan
            h.update(k.encode())
            h.update(v.tobytes())
    return mode,len(order),h.hexdigest()


def all_epochs():
    client=rr.Client()
    if "pilots" in sys.argv:
        rows=[("HD202410A",A,"RV"),("HD202410A",A,AST),("HD202410B",B,"RV"),
              ("HD202410B",B,AST),("BH1",BH,AST)]
    else:
        matches=load("matches.csv")
        assert len(matches)>=64
        rows=[("HD202410A",A,"RV"),("HD202410B",B,"RV")]
        rows.extend((z["code"],z["dr4"],AST) for z in matches if z["dr4"] and
                    (z["role"]!="control" or z["code"].endswith("_1")))
    out=[]
    for i,(code,sid,product) in enumerate(rows):
        try:
            mode,n,hashcode=fetch(client,sid,product,product==AST and "_" not in code)
        except (requests.RequestException,zipfile.BadZipFile) as ex:
            print("network",code,type(ex).__name__,flush=True)
            mode,n,hashcode="error",0,""
        out.append(dict(code=code,source_id=sid,product=product,visits=n,sha256=hashcode))
        print(i,code,product,mode,n,client.total,flush=True)
        if "pilots" not in sys.argv:
            save("epoch_inputs.csv",out)


if __name__=="__main__":
    all_epochs()
