"""Gaia DataLink spectral access. Choose visits by frozen metadata before reading pixels."""
from service import *
from astropy.io import fits
import zipfile

CONTROLS=("HD202410A","BH1")
NEW=("C23","C48")


def rows(code,part):
    r=[a for a in load("rvs_forecasts.csv") if a["code"]==code and a["part"]==part]
    return [s for s in r if s["mode"]==r[0]["mode"]]


def acquire(code):
    assert code in NEW+CONTROLS
    p=SCR/(code+"_RVS.fits")
    if p.exists():
        return p
    sid=rows(code,"train")[0]["source_id"]
    params=dict(VALID_DATA="false",ID=str(sid),RELEASE="Gaia DR4",DATA_STRUCTURE="DATAMODEL_GAIA",
                FORMAT="fits",RETRIEVAL_TYPE="EPOCH_SPECTRUM_RVS",USE_ZIP_ALWAYS="true")
    for trial in range(4):
        try:
            time.sleep(2+15*trial)
            r=SESSION.get("https://gea.esac.esa.int/data-server/data",params=params,timeout=(25,180))
            r.raise_for_status()
            with zipfile.ZipFile(io.BytesIO(r.content)) as archive:
                files=[f for f in archive.namelist() if f.lower().endswith(".fits")]
                assert len(files)==1
                raw=archive.read(files[0])
            assert raw.startswith(b"SIMPLE")
            p.write_bytes(raw)
            return p
        except (requests.RequestException,zipfile.BadZipFile) as ex:
            print("network retry",code,trial,type(ex).__name__,flush=True)
            if trial==3:
                raise


def observations(code,part,unlock=False):
    if code in NEW and part=="valid":
        assert unlock and (ROOT/"rvs_frozen.csv").exists()
    labels=rows(code,part)
    output=[]
    with fits.open(acquire(code),memmap=True) as hdul:
        z=hdul[1].data
        lookup={int(k):i for i,k in enumerate(z["transit_id"])}
        assert len(lookup)==len(z)
        for label in labels:
            tid=int(label["transit_id"])
            if tid not in lookup:
                continue
            row=z[lookup[tid]]
            assert int(row["source_id"])==int(label["source_id"]) and int(row["transit_id"])==tid
            assert abs(float(row["obs_time_rv"])+2455197.5-num(label,"bjd_tcb"))<.0005
            out=dict(label)
            out.update(flux=np.array(row["flux"],float),error=np.array(row["flux_error"],float),
                       ccd=int(row["combined_ccds"]))
            output.append(out)
    return output


if __name__=="__main__":
    import sys
    sample=CONTROLS+(NEW if "--train" in sys.argv else ())
    for code in sample:
        data=observations(code,"train")
        print(code,"training",len(data),flush=True)
        if code in CONTROLS:
            print("control",code,len(observations(code,"valid")),flush=True)
