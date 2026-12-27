"""Small batches of Gaia DR4 transit photometry, retaining all detector flags."""

import io
import time
import zipfile
from concurrent.futures import ThreadPoolExecutor

import numpy as np
from astropy.io import fits

from catalog import HERE, ID, SCR, pd, requests, sha256, write


def pack(ids):
    names = ",".join(map(str, ids))
    key = sha256(names.encode()).hexdigest()[:14]
    file = SCR / ("epochs_" + key + ".fits")
    params = {
        "VALID_DATA": "false",
        "ID": names,
        "RELEASE": "Gaia DR4",
        "DATA_STRUCTURE": "DATAMODEL_GAIA",
        "FORMAT": "fits",
        "RETRIEVAL_TYPE": "EPOCH_PHOTOMETRY",
        "USE_ZIP_ALWAYS": "true",
    }
    if not file.exists():
        for trial in range(4):
            time.sleep(2 + 15 * trial)
            print(time.strftime("%T", time.gmtime()), "start", key, len(ids), trial, flush=True)
            try:
                r = requests.get(
                    "https://gea.esac.esa.int/data-server/data", params=params, timeout=(20, 325)
                )
                r.raise_for_status()
                with zipfile.ZipFile(io.BytesIO(r.content)) as z:
                    (p,) = [k for k in z.namelist() if k.endswith(".fits")]
                    content = z.read(p)
                    assert content.startswith(b"SIMPLE")
                    file.write_bytes(content)
                break
            except (requests.RequestException, zipfile.BadZipFile) as e:
                print(key, str(e)[:110], flush=True)
                if trial == 3:
                    raise
    x = fits.getdata(file, 1)
    assert set(x[ID]) <= set(ids)
    cols = [
        ID,
        "transit_id",
        "g_n_obs",
        "g_obs_time",
        "g_flux",
        "bp_flux",
        "rp_flux",
        "transit_acq_flags",
        "transit_proc_flags",
    ]
    d = pd.DataFrame({c: x[c].astype(x[c].dtype.newbyteorder("=")) for c in cols})
    flags = np.vstack(x["phot_ccd_proc_flags"])
    for j in range(1, 10):
        d[f"af{j}"] = flags[:, j]
    d["bp_flag"] = flags[:, 10]
    d["rp_flag"] = flags[:, 11]
    print(
        time.strftime("%T", time.gmtime()),
        "done",
        key,
        len(ids),
        d.source_id.nunique(),
        len(d),
        flush=True,
    )
    meta = {
        "batch": key,
        "expected": len(ids),
        "sources": d.source_id.nunique(),
        "transits": len(d),
        "sha256": sha256(file.read_bytes()).hexdigest(),
    }
    return meta, d


def batches():
    """Preserve the two initial DataLink batches and sky ordering of the rest."""
    x = pd.read_csv(HERE / "sample.csv")
    ids = x.source_id.to_numpy()
    first = ids[:36]
    check = x.loc[x.star.isin(pd.read_csv(HERE / "clocks.csv").star.iloc[50:100]), ID].values[:6]
    chunks = [first, check]
    names = pd.read_csv(HERE / "clocks.csv").star
    for block in (names[:350], names[400:], names[350:400]):
        rest = np.setdiff1d(x.loc[x.star.isin(block), ID].values, np.r_[first, check])
        chunks.extend(rest[j : j + 28] for j in range(0, len(rest), 28))
    return chunks


def collect():
    with ThreadPoolExecutor(3) as pool:
        out = list(pool.map(pack, batches()))
    meta = pd.DataFrame([m for m, x in out])
    all_epochs = pd.concat([x for m, x in out], ignore_index=True).sort_values([ID, "transit_id"])
    assert not all_epochs.duplicated([ID, "transit_id"]).any()
    write(meta, "files.csv")
    write(all_epochs, "epochs.csv.gz")
    print("downloaded", len(all_epochs), all_epochs.source_id.nunique(), flush=True)


if __name__ == "__main__":
    collect()
