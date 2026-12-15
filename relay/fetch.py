"""Retrieve only one predeclared half of the Kepler long-cadence data at a time."""
from sample import ROOT, SCR, np, pd
from datetime import datetime, timezone
from astropy.io import fits
from urllib3.util.retry import Retry
import hashlib, io, json, os, requests, sys, time, traceback
import xml.etree.ElementTree as ET

BASE = "https://stpubdata.s3.amazonaws.com/"
IDS = "2009131105131 2009166043257 2009259160929 2009350155506 2010078095331 2010174085026 2010265121752 2010355172524 2011073133259 2011177032512 2011271113734 2012004120508 2012088054726 2012179063303 2012277125453 2013011073258 2013098041711 2013131215648".split()
COLS = "TIME CADENCENO SAP_QUALITY SAP_FLUX SAP_FLUX_ERR PDCSAP_FLUX PDCSAP_FLUX_ERR SAP_BKG MOM_CENTR1 MOM_CENTR2 POS_CORR1 POS_CORR2".split()
HTTP = requests.Session()
HTTP.mount("https://", requests.adapters.HTTPAdapter(max_retries=Retry(
    total=4, status_forcelist=[429,500,502,503,504], backoff_factor=2)))
LIMIT = datetime(2026,12,16,0,10,tzinfo=timezone.utc)

def now():
    return datetime.now(timezone.utc)

def get(url, params=None):
    if now() >= LIMIT and "--replay" not in sys.argv:
        raise SystemExit("Local campaign deadline reached. See the partial cache.")
    r = HTTP.get(url, params=params, timeout=(15,75))
    r.raise_for_status()
    return r.content

def filelist(kic, start):
    name = f"{kic:09d}"
    prefix = f"kepler/public/lightcurves/{name[:4]}/{name}/"
    path = SCR / f"{name}.xml"
    if not path.exists():
        data = get(BASE, {"list-type":2, "prefix":prefix})
        assert ET.fromstring(data).find("{*}IsTruncated").text == "false"
        path.write_bytes(data)
        time.sleep(0.5)
    tree = ET.fromstring(path.read_bytes())
    files = []
    for element in tree.findall("{*}Contents"):
        key = element.find("{*}Key").text
        if not key.endswith("_llc.fits"):
            continue
        assert key.startswith(prefix+"kplr"+name+"-")
        q = IDS.index(key.split("-")[-1].split("_")[0])
        if start <= q < start+9:
            files.append((q, BASE+key, int(element.find("{*}Size").text)))
    assert len(set(q for q,_,_ in files)) == len(files)
    return sorted(files)

def folder(kic):
    return SCR / str(kic)

def fetch(kic,q,url,nbytes):
    target = folder(kic) / f"q{q:02d}.npz"
    meta = target.with_suffix(".json")
    if target.exists() and meta.exists():
        record = json.loads(meta.read_text())
        assert record["url"] == url and record["bytes"] == nbytes
        return record
    data = get(url)
    assert len(data) == nbytes
    with fits.open(io.BytesIO(data), memmap=False) as ff:
        primary = ff[0].header
        header = ff[1].header
        assert int(primary["KEPLERID"]) == kic and primary["QUARTER"] == q
        assert header["BJDREFI"]+header.get("BJDREFF",0) == 2454833
        assert header["TIMESYS"].strip() == "TDB"
        lc = ff[1].data
        a = {c:np.array(lc[c], dtype=lc[c].dtype.newbyteorder("=")) for c in COLS}
        assert np.all(np.diff(a["CADENCENO"]) > 0) and np.isfinite(a["TIME"]).any()
        record = dict(kic=int(kic),quarter=q,url=url,bytes=nbytes,sha256=hashlib.sha256(data).hexdigest(),
                      rows=len(lc),cadence_first=int(a["CADENCENO"][0]),cadence_last=int(a["CADENCENO"][-1]),
                      exposure_days=float(header["TIMEDEL"]),crowding=float(header.get("CROWDSAP",np.nan)),
                      aperture_fraction=float(header.get("FLFRCSAP",np.nan)))
    with target.with_suffix(".tmp").open("wb") as stream:
        np.savez_compressed(stream, **a)
    target.with_suffix(".tmp").replace(target)
    meta.write_text(json.dumps(record))
    print(now().isoformat(timespec="seconds"),kic,q,nbytes,record["rows"],flush=True)
    time.sleep(float(os.environ.get("RELAY_DELAY","4")))
    return record

def main(split, test):
    SCR.mkdir(parents=True, exist_ok=True)
    hosts = pd.read_csv(ROOT / "planets.csv").kepid.unique()
    start = 0 if split == "early" else 9
    if start:
        assert len(pd.read_csv(ROOT/"predictions.csv")) == 10 and (ROOT/"lock.json").exists()
    for attempt in range(3):
        records = []
        failed = []
        for kic in hosts:
            try:
                folder(kic).mkdir(exist_ok=True)
                files = filelist(kic,start)
                rows = []
                for q,url,n in files:
                    rows.append(fetch(kic,q,url,n))
                    if test:
                        return
                done = folder(kic) / (split+".json")
                done.with_suffix(".tmp").write_text(json.dumps(rows,indent=2))
                done.with_suffix(".tmp").replace(done)
                records.extend(rows)
            except Exception:
                traceback.print_exc()
                failed.append(int(kic))
                if test:raise
                time.sleep(20)
        print("Attempt",attempt+1,"incomplete",failed,flush=True)
        if not failed:break
    if failed:raise RuntimeError(failed)
    pd.DataFrame(records).to_csv(ROOT/f"{split}_files.csv",index=False,lineterminator="\n")
    print("Completed",split,len(hosts),len(records),sum(x["bytes"] for x in records),flush=True)

if __name__ == "__main__":
    main("late" if "--late" in sys.argv else "early", "--one" in sys.argv)
